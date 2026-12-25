---
title: "Sensitivity, Negative Controls & Partial Identification"
subtitle: "What Remains When Identification Assumptions Are Not Exact"
seriesline: "Foundations of Information Systems Economics · Chapter 25"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 25 · Sensitivity, Negative Controls & Partial Identification"
---

## Introduction

Nova's results table survives the familiar endurance test: add higher-order control terms, drop outliers, switch to robust standard errors, and the coefficient on the AI sales assistant stays around $0.696$, with a standard error of only $0.023$. Then the researcher moves an outcome determined before treatment to the left-hand side and still estimates an "effect" of $0.413$. The AI had not yet arrived, and the regression has already improved its past.

You cannot fix this by tacking on one more robustness column. If unobserved managerial ability raises both the probability of adoption and sales, the question you actually need to ask is: how strong would that confounding have to be to push the conclusion across zero, or across a threshold that matters for a decision? Nova's true effect is only $0.200$; the significance is rock solid, and that does nothing to stop the point estimate from being badly wrong.

This chapter therefore turns identification assumptions from a switch into a dial. Unconfoundedness, parallel trends, the exclusion restriction, and continuity at the cutoff are no longer merely declared "plausible"; we let them depart by an interpretable amount and watch how the estimate, the identified set, and the policy choice move. The tools fall into three groups. A falsification test carries the main analysis over unchanged to a question whose answer is known to be zero and looks for traces of a failed assumption: negative controls, lagged outcomes, and a second control group belong to this group. Sensitivity analysis writes the failure as a parameter and asks how large the parameter must be before the conclusion flips: the robustness value, Rosenbaum's $\Gamma$, Oster's $\delta$, and the direct effect of an instrument. Partial identification honestly reports a set when the data are not enough to deliver a point: worst-case bounds and Lee bounds.

The three groups answer "has the failure left a trace?" and "how strong must the failure be to change the conclusion?"; none of them answers "how likely is the failure?" That last question can only be handed to institutional knowledge and to comparisons with observed covariates. Sensitivity analysis is not an insurance policy stapled onto the original conclusion; it answers which specific failure mechanism, at what magnitude, would be enough to change the action we would take. Section 6 runs every tool on Nova and its three extended worlds and collects the results in a minimal reporting table.

## 1 A Significant but Untrustworthy $0.696$

Nova has 8,000 merchants. Whether a merchant adopts the AI assistant is not random: merchants with stronger management capability are more willing to adopt and also better at selling. The researcher observes baseline performance $X$ but cannot see management capability $U$.

Regressing log sales $Y$ on adoption $D$ and $X$ gives $\widehat\tau=0.696$, with an SE of $0.023$. The conventional output would report a tiny p-value. If an oracle put $U$ into the regression as well, the coefficient would fall to $0.177$, close to the true effect $\tau=0.200$. Significance does not protect the researcher from omitted-variable bias (OVB), because the larger the sample, the more precisely even the wrong conditional mean can be estimated.

Now look at an outcome fixed before treatment: pre-policy complaints. AI adoption cannot reach back and change past complaints, yet the same naive regression returns $0.413$. This is not another treatment effect; it is a diagnostic signal that the design has failed.

The three numbers have different jobs. The figure $0.696$ is the estimate the researcher holds; $0.177$ only a simulation can supply, because it uses the unobservable $U$; $0.413$ is a diagnostic the researcher can compute as well. A real study has only the first and the third number, and the tools of this chapter must answer, without an oracle, how far the first number may be from the truth, and how far it must be before the conclusion changes.

::: {.warning}
Sensitivity analysis does not prove that "the result must be right"; it makes public how strong an assumption the conclusion requires. Nor is a negative control an automatic corrector; it is first of all a way to probe residual bias using a relationship that should be zero in theory.
:::

## 2 From Point Identification to a Sensitivity Region

The estimand has not changed: $\tau$ is the average effect of adoption on log sales. What changes is how the identifying assumption is written. Let $\eta$ be a sensitivity parameter that measures how far the assumption departs, with $\eta = 0$ corresponding to the assumption holding exactly; given $\eta$, the data and the assumptions can only confine $\tau$ to an identified set $[\tau_L(\eta), \tau_U(\eta)]$. The sensitivity and partial-identification tools of this chapter all fit this map (falsification tests do not, and $\Gamma$ gives a bound on a p-value); they differ in which kind of failure $\eta$ measures. They are always used in three steps: first write down how the assumption would fail, then choose an $\eta$ that corresponds to this failure and has interpretable units, and finally report the $\eta$ at which the conclusion flips and compare it with quantities that can be observed.

### 2.1 Three Different Kinds of Uncertainty

Sampling uncertainty comes from observing only a finite sample and is expressed through the SE and the confidence interval. Specification uncertainty comes from the many defensible analytic choices. Identification uncertainty comes from the fact that the core untestable assumptions may hold only approximately. This chapter focuses on the third kind, which does not vanish as $N$ grows. Nova's standard error, $0.023$, belongs to the first kind; changing the controls or dropping outliers belongs to the second; the distance between $0.696$ and $0.200$ belongs to the third, and no sample size will shrink it.

### 2.2 Parameterizing Omitted-Variable Bias

In a linear model, the bias that an unobserved $U$ imparts to the treatment coefficient is jointly determined by two relationships: how much $U$, given $X$, predicts $D$, and how much $U$, given $(D,X)$, predicts $Y$. Cinelli and Hazlett use partial $R^2$ to put both on a comparable scale (see Cinelli and Hazlett 2020, §4.1):

$$R^2_{D\sim U\mid X},\qquad R^2_{Y\sim U\mid D,X}.$$

After controlling for $X$, the first is the share of the residual variance of $D$ explained by $U$; after controlling for $(D,X)$, the second is the share of the residual variance of $Y$ explained by $U$.

::: {.assumption}
**A1 (full regression including $U$)** If $U$ were observable, the treatment coefficient of the regression $Y_i = \tau D_i + X_i'\beta + \lambda U_i + \varepsilon_i$ would be the causal effect: given $(X_i, U_i)$ the treatment is as good as randomly assigned, and the outcome is linear in $(D_i, X_i, U_i)$. The naive regression without $U$ gives $\widehat\tau$, and the regression with $U$ gives $\hat\tau_{\mathrm{full}}$.
:::

::: {.theorem}
**Theorem 1 (the partial $R^2$ form of OVB; Cinelli and Hazlett 2020, §4.1, equations (8) and (13))** Write $\widehat{\mathrm{bias}} \equiv \widehat\tau - \hat\tau_{\mathrm{full}}$, and let $\widehat{\mathrm{se}}(\widehat\tau)$ and $\mathrm{df}$ be the standard error of the treatment coefficient and the residual degrees of freedom in the naive regression. Then

$$|\widehat{\mathrm{bias}}|=\widehat{\mathrm{se}}(\widehat\tau)\,\sqrt{\mathrm{df}}\,\sqrt{\frac{R^2_{Y\sim U\mid D,X}\,R^2_{D\sim U\mid X}}{1-R^2_{D\sim U\mid X}}},$$

and the sign of the bias is the sign of the product of the two partial correlations. Under A1, $\hat\tau_{\mathrm{full}}$ is a consistent estimator of $\tau$, so the expression above estimates the bias of the naive estimate relative to the truth.
:::

The proof sketch has three steps. Step one: by the Frisch-Waugh-Lovell theorem, the bias is the product of two coefficients: the coefficient obtained, after controlling for $X$, from regressing $U$ on $D$ (how much $U$ differs between the two groups), multiplied by the coefficient obtained, after controlling for $(D,X)$, from regressing $Y$ on $U$ (the impact of $U$ on the outcome). Step two: write each coefficient as a partial correlation times a ratio of standard deviations; the squared partial correlations are the two partial $R^2$, and the ratio of the two residual standard deviations of $U$ equals $1/\sqrt{1-R^2_{D\sim U\mid X}}$. Step three: the remaining ratio $\mathrm{sd}(Y^{\perp X,D})/\mathrm{sd}(D^{\perp X})$ equals $\widehat{\mathrm{se}}(\widehat\tau)\sqrt{\mathrm{df}}$ of the naive regression (see Cinelli and Hazlett 2020, §4.1, equations (7) to (9)). The whole derivation is least-squares algebra and involves no approximation.

In words: the bias depends only on two dimensionless strengths, plus the standard error and degrees of freedom already on the naive regression table. When $R^2_{D\sim U\mid X}$ is close to zero the bias must be small; when $R^2_{Y\sim U\mid D,X}$ is close to zero the bias is also small, as long as $R^2_{D\sim U\mid X}$ is not close to one; the denominator $1-R^2_{D\sim U\mid X}$ shows that a $U$ that nearly determines the treatment can cause an arbitrarily large bias. Nova is a simulation, so $U$ is in the data: its two partial $R^2$ are $0.136$ and $0.406$, and substituting them gives $0.519$, exactly the difference between $0.696$ and $0.177$. Merely saying "there might be unobserved confounding" is too broad; a sensitivity contour asks where the two partial $R^2$ values would have to fall before the adjusted effect reaches zero.

::: {.intuition}
Omitted-variable bias is "impact times imbalance": the impact of $U$ on the outcome, times the difference, after controlling for $X$, between adopters and non-adopters in $U$. In Nova, each standard deviation of management capability raises the log-odds of adoption by 0.9 and sales by $0.65$; adopters have higher $U$ on average, and this slice of the sales gap is credited to the assistant. The partial $R^2$ form replaces both "impact" and "imbalance" by "how much residual variance is explained," so the two numbers can be compared on the same ruler with any observed covariate.
:::

The $U$ in A1 need not be a single variable. If what is omitted is a group of variables, or includes nonlinear terms and a misspecified functional form, they can be combined into the linear combination that enters the full regression: its partial $R^2$ with the outcome is the same as the group's, and its partial $R^2$ with the treatment is no larger than the group's. Substituting the group's two partial $R^2$ into Theorem 1 therefore gives an upper bound on the bias (see Cinelli and Hazlett 2020, §4.5). Sensitivity analysis can thus discuss "all omitted factors together" at once.

### 2.3 Robustness Value

Write $f = |t|/\sqrt{\mathrm{df}}$, where $t$ is the t-value of the treatment coefficient in the naive regression; $f^2 = R^2_{Y\sim D\mid X}/(1-R^2_{Y\sim D\mid X})$, where $R^2_{Y\sim D\mid X}$ is the share of the outcome's residual variance, after controlling for $X$, that $D$ explains.

::: {.theorem}
**Theorem 2 (robustness value; Cinelli and Hazlett 2020, §4.3, equations (18) to (20))** Under A1:

(i) a confounder whose two partial $R^2$ both equal

$$\mathrm{RV} = \tfrac{1}{2}\Big(\sqrt{f^4 + 4f^2} - f^2\Big)$$

drives the estimate exactly to zero when the bias points toward zero;

(ii) a confounder whose two partial $R^2$ are both no larger than $\mathrm{RV}$ cannot push the estimate past zero; to push it to zero, at least one partial $R^2$ must be no smaller than $\mathrm{RV}$;

(iii) the set of all combinations that bring the estimate exactly to zero is the curve $R^2_{D\sim U\mid X} = f^2/(R^2_{Y\sim U\mid D,X} + f^2)$; its value at $R^2_{Y\sim U\mid D,X} = 1$ equals $R^2_{Y\sim D\mid X}$;

(iv) replacing $f$ by $f_\alpha = f - |t^*_{\alpha,\mathrm{df}-1}|/\sqrt{\mathrm{df}-1}$ (where $t^*$ is the two-sided critical value at level $\alpha$, with zero taken when $f_\alpha \leq 0$), the same formula gives $\mathrm{RV}_\alpha$: provided $\mathrm{RV}_\alpha > 1 - 1/f^2$ (which always holds when $f \leq 1$), a confounder whose two partial $R^2$ are both below $\mathrm{RV}_\alpha$ cannot make the adjusted $1-\alpha$ interval cover zero.
:::

The proof sketch runs as follows. The bias in Theorem 1 increases monotonically in both partial $R^2$. Setting both equal to $\mathrm{RV}$ and the bias equal to $|\widehat\tau|$ gives the quadratic equation $\mathrm{RV}^2=f^2(1-\mathrm{RV})$, whose positive root is (i). Monotonicity gives (ii): when neither strength exceeds $\mathrm{RV}$, the bias does not exceed the bias at the point on the diagonal, $|\widehat\tau|$. Setting the bias equal to $|\widehat\tau|$ and solving for $R^2_{D\sim U\mid X}$ gives (iii), and substituting $R^2_{Y\sim U\mid D,X}=1$ gives $f^2/(1+f^2)=R^2_{Y\sim D\mid X}$. (iv) repeats the same algebra for the adjusted t-value, with the adjusted standard error given by equation (12) of the paper; in the rare case $\mathrm{RV}_\alpha \leq 1 - 1/f^2$, the reduction in the standard error that comes with a stronger outcome side outweighs the bias, and the paper gives a separate formula (see Cinelli and Hazlett 2020, §4.3).

In words: $\mathrm{RV}$ is a lower bound on the larger of the two partial $R^2$, not a lower bound on either one separately. It says "a confounder that exceeds $\mathrm{RV}$ on neither side cannot overturn the conclusion," not "a confounder must reach $\mathrm{RV}$ on both sides": a combination that is weaker than $\mathrm{RV}$ on one side and strong enough on the other also lies on the zero contour, and the extreme case is the end point in (iii). Plugging in the t-value and $\mathrm{df}$ of Nova's regression, the robustness value of the point estimate against zero is $0.287$, $\mathrm{RV}_\alpha$ at the 5% level is $0.271$, and $R^2_{Y\sim D\mid X}=0.103$. So an unobserved factor that exceeds $28.7\%$ on neither side cannot push $0.696$ past zero, while a factor that explains all of the outcome's residual variance needs to explain only $10.3\%$ of the treatment's residual variance. In the simulation the true $U$ has $0.136$ on the treatment side, below $\mathrm{RV}$, and $0.406$ on the outcome side, above $\mathrm{RV}$: it does not push the estimate to zero, yet it pulls the estimate from $0.696$ to $0.177$. $\mathrm{RV}$ answers "how strong must the confounding be," not "how likely is confounding this strong"; it is neither large nor small in itself and has to be compared against observed benchmark covariates (Section 4.2).

These numbers use only the regression table, and they are also the first entries of the minimal reporting table in Section 4.7. Nova's t-value is $30.36$ and $\mathrm{df}$ is 7,997, so $f^2 = t^2/\mathrm{df} = 0.115$; substituting into (i) gives $0.287$, and into (iii) gives $f^2/(1+f^2) = 0.103$. No information about $U$ is needed, so a reader can recompute them for any published regression table. $\mathrm{RV}_\alpha$ is always smaller than $\mathrm{RV}$, because all it requires is that the interval touch zero; the two get closer as the sample grows, while $\mathrm{RV}$ itself does not change with the sample size: it is an identification problem, not a sampling problem. Geometrically, one end of the zero contour tends to $R^2_{D\sim U\mid X} = 1$, $R^2_{Y\sim U\mid D,X} = 0$, and the other end lies at $R^2_{Y\sim U\mid D,X} = 1$, $R^2_{D\sim U\mid X} = R^2_{Y\sim D\mid X}$, the lowest treatment-side strength anywhere on the curve; $\mathrm{RV}$ is where the contour meets the diagonal, that is, the point on the curve at which the larger of the two strengths is smallest, and it is not the only point that overturns the conclusion.

### 2.4 Bounds and the Identified Set

If the researcher is willing to assume only that the absolute bias is no larger than $B$, then the treatment effect is no longer a point but lies in an identified set, which is estimated by

$$\widehat\Theta(B)=[\widehat\tau-B,\widehat\tau+B].$$

Setting $B=0$ recovers point identification; as $B$ grows, the set widens. Nova's set first includes zero at $B=0.696$; to include the true value $0.200$, $B$ must reach the actual bias, $0.496$. The unit of $B$ is log sales, so the reader can ask directly: is an omitted factor that could open a gap of half a log point between the two groups' sales credible in this industry? That is exactly the benefit of writing the assumption as a parameter. The identified set is a population concept: under the given assumptions, it is the set of all parameter values compatible with the observable distribution; a bound that equals this set exactly, with no superfluous values, is sharp and cannot be narrowed further. Missing outcomes are another source of identified sets: when the outcome is bounded, worst-case bounds can be written without any assumption about the missing units, and adding monotone selection narrows them (Section 3.5). A wide set is not a failure of the method; it is the amount of information that the data and assumptions can support, and the end points of an estimated set still carry sampling error (Section 4.5).

The partial identification of this chapter starts from loosening unconfoundedness, parallel trends, or selection assumptions; Chapter 32 turns to structural partial identification in games, where the sets come from multiple equilibria and an unspecified equilibrium selection. The common principle is: if the data and credible assumptions support only a set, you should not force out a spuriously precise point.

### 2.5 Breakdown Point and Breakdown Frontier

The breakdown point is the smallest departure from an assumption at which a given conclusion just stops holding. Each breakdown value of this chapter corresponds to one failure mechanism: $\mathrm{RV}$ (Section 2.3), $\Gamma_{\mathrm{bd}}$ (Section 3.4), $\delta_{\mathrm{bd}}$ (Section 3.6), and the breakdown value for the direct effect of an instrument (Section 3.7). When several assumptions loosen at once, the breakdown frontier traces out the boundary combinations. For example, if we allow both selection on unobservables and a failure of rank invariance, which combinations still guarantee that more than half of the units benefit (see Masten and Poirier 2020)? This representation is closer to the substantive uncertainty than listing dozens of specification coefficients. For Nova, if one worries at the same time about the omitted management capability and about selective missingness of the outcome, one can draw, in the plane spanned by "confounding strength" and "the difference between the two groups' recording rates," the curve on which the conclusion just flips.

To summarize: sampling, specification, and identification uncertainty are distinct; partial $R^2$ turns omitted confounding into two interpretable strengths, and the robustness value is a lower bound on the larger of the two; bounds and the breakdown frontier report what we can still learn once assumptions are loosened.

## 3 Identification: Falsification, Sensitivity Parameters, and Sets

This section has three groups. Sections 3.1 to 3.3 are falsification tests: placebo tests fall into three kinds according to whether they change the outcome, the treatment, or the population (the classification follows Eggers, Tuñón and Dafoe 2024), and the second control group comes in Section 3.3. Sections 3.4 to 3.7 give each of four failure mechanisms a sensitivity parameter and a theorem. Sections 3.8 and 3.9 discuss how a parameter connects to a mechanism and to a decision.

### 3.1 Negative-Control Outcome

A negative-control outcome $Y_i^{NC}$ is one that theory says should not be affected by treatment, yet that shares part of the confounding structure with the target outcome. If

$$Y_i^{NC}(1)=Y_i^{NC}(0),$$

but $D$ still significantly predicts $Y^{NC}$ after adjustment, then at least one of unconfoundedness and the measurement process is at fault. Nova's pre-policy complaints are fixed before adoption, so the coefficient of $0.413$ cannot be interpreted as a causal effect.

::: {.assumption}
**A2 (negative-control validity)** The negative-control outcome is not affected by treatment or its versions, but it shares with the target outcome the source of unobserved bias the researcher wants to probe; its measurement error and sample selection must also not mechanically manufacture a treatment association.
:::

The phrase "shared source of bias" is crucial. An old variable with nothing to do with management capability, even with a coefficient of zero, cannot rule out management confounding. A negative control must be chosen from domain theory, not by picking some pre-treatment outcome from the database at random.

The paragraph on placebo outcomes in Section 7 of Chapter 17 turns the test on pre-treatment outcomes into active circumstantial evidence; here it is placed in a classification by what is changed, together with what it can and cannot show. The most common placebo outcome is a lagged outcome $Y_i^{\mathrm{pre}}$, such as last year's sales: it is determined before any treatment, so the first half of A2 is guaranteed by the order of time; the second half requires that the $U$ driving this year's sales also drive last year's. Section 6.8 of Chapter 17 ran the same test on pre-treatment outcomes in Northwind and showed both a pass and a failure; two readings are added here. First, a placebo detects bias but does not measure it. Suppose $Y_i^{\mathrm{pre}}$ and $Y_i(0)$ are both linear in $X_i$ and $U_i$, with loadings on $U_i$ of $\lambda_{\mathrm{pre}}$ and $\lambda$ respectively, and that the two regressions use the same sample and the same controls. OLS coefficients are linear in the outcome; $X$ and the constant are fully absorbed in both regressions, and only the $U$ term remains:

$$\hat\theta^{\mathrm{pre}} \approx \lambda_{\mathrm{pre}}\,\kappa,\qquad \widehat{\mathrm{bias}} \approx \lambda\,\kappa,$$

where $\hat\theta^{\mathrm{pre}}$ is the placebo coefficient, $\kappa$ is the coefficient obtained, after controlling for $X$, from regressing $U$ on $D$, that is, the imbalance between the two groups in $U$, and the approximation drops the noise terms of the two regressions. A zero placebo means either that there is no imbalance or that $U$ does not enter the lagged outcome; the ratio of the placebo coefficient to the bias is the ratio of the loadings, $\lambda_{\mathrm{pre}}/\lambda$. In the world of Section 6.5, last year's sales load 0.50 on $u$ and this year's load 0.65, so the placebo reveals only part of the bias. Second, passing a placebo does not prove the assumption: it cannot see confounding that works only through the gains from treatment, or confounding that does not enter $Y^{\mathrm{pre}}$; when the interval is wide enough to cover both zero and a meaningful bias, passing carries almost no information. When the assumption holds, a placebo interval covering zero in a single sample is itself an event of probability about 95%, and the report should treat it as one test, not as a proof.

### 3.2 Negative-Control Exposure

A negative-control exposure $D_i^{NC}$ changes the treatment: theory says it does not affect the target outcome, but it shares the confounding with the real exposure. A future treatment, a wrong time window, or a policy of the same kind that has no effect can sometimes serve. If it predicts the current outcome, that points to a residual time trend, selection, or measurement leakage. The lead coefficients before treatment in an event study are of this kind: the pre-trend test of Chapter 21 amounts to moving the treatment date to before the treatment and looking at the "effect." For Nova, merchants that adopt only next year can serve as this year's $D_i^{NC}$: next year's adoption cannot affect this year's sales, so if it still predicts this year's sales after controlling for $X$, the adopters were different to begin with. It complements the placebo outcome: a placebo outcome checks whether pre-treatment outcomes have been evened out, a negative-control exposure checks whether the assignment of treatment itself carries selection related to the outcome, and so it can detect the kind of selection that does not enter the lagged outcome. Like a negative-control outcome, it has diagnostic power only when it shares the source of bias.

### 3.3 Placebo Population and a Second Control Group

The third kind of placebo changes the population: rerun the main analysis on units where the treatment cannot possibly work. For example, if the assistant serves only physical goods, and comparing adopters with non-adopters among merchants of purely virtual goods, by the same rules, also yields a positive "effect," that difference can come only from selection. The answer is known to be zero, but the premise is still that the placebo population shares the selection mechanism of the target population: if virtual-goods merchants never go through the same offer and adoption process, their "pass" says nothing about selection among physical-goods merchants. The common logic of the three kinds of placebo is to keep the parts of the main analysis that might go wrong, swap out the true effect, and see whether what remains is zero; which part is changed determines which kind of bias the test can detect.

A second control group is another kind of falsification. The paragraph on the "second control group" in Section 7 of Chapter 17 covers the testing side: if the two control groups still differ in outcomes after adjusting for $X$, at least one of them is not comparable with the treated group (see Rosenbaum 1987, p. 297). The other side is bracketing: if the biases of the two control groups have opposite signs, the true value lies between the two estimates. Let $G_i \in \{\mathrm{T}, \mathrm{I}, \mathrm{II}\}$ denote the treated group and the two control groups and $\mathrm{ATT} = \mathbb{E}[Y_i(1) - Y_i(0) \mid G_i = \mathrm{T}]$, and for control group $g$ define the comparison and the bias, adjusted for $X$, as

$$\begin{aligned}
&\Delta_g \equiv \mathbb{E}\Big[\mathbb{E}[Y_i \mid G_i = \mathrm{T}, X_i] \\
&\qquad - \mathbb{E}[Y_i \mid G_i = g, X_i] \,\Big|\, G_i = \mathrm{T}\Big],
\end{aligned}$$

$$\begin{aligned}
&B_g \equiv \mathbb{E}\Big[\mathbb{E}[Y_i(0) \mid G_i = \mathrm{T}, X_i] \\
&\qquad - \mathbb{E}[Y_i(0) \mid G_i = g, X_i] \,\Big|\, G_i = \mathrm{T}\Big].
\end{aligned}$$

::: {.assumption}
**A3 (the two control groups are biased in opposite directions)** Neither control group is treated, so its observed outcome is $Y_i(0)$; at every value of $X$ in the treated group both control groups have units; and $B_{\mathrm{I}} \geq 0 \geq B_{\mathrm{II}}$.
:::

::: {.theorem}
**Theorem 3 (bracketing with two control groups; for the idea of bracketing see Rosenbaum 1987, §3.5)** (i) For each control group, $\Delta_g = \mathrm{ATT} + B_g$. (ii) Under A3, $\Delta_{\mathrm{II}} \leq \mathrm{ATT} \leq \Delta_{\mathrm{I}}$. (iii) $\Delta_{\mathrm{I}} - \Delta_{\mathrm{II}} = B_{\mathrm{I}} - B_{\mathrm{II}}$ is identified from the data; it is zero when both control groups are comparable, but its being zero does not show that both biases are zero.
:::

The proof sketch runs as follows. The treated group's observed outcome is $Y_i(1)$, so $\mathbb{E}[Y_i \mid G_i = \mathrm{T}, X_i] = \mathbb{E}[Y_i(1) \mid G_i = \mathrm{T}, X_i]$; adding and subtracting $\mathbb{E}[Y_i(0) \mid G_i = \mathrm{T}, X_i]$ between this and the control group's mean, and then averaging over the treated group's $X$, gives (i). (ii) follows directly from (i) and the signs in A3. (iii) Subtracting the two expressions cancels $\mathrm{ATT}$; the difference is zero whenever the two biases are equal, whether or not they are zero. The signs in A3 can be derived from more primitive conditions: there is a single unobserved factor $U$ (given $X$ and $U$, the distribution of $Y(0)$ does not depend on the group); given $X$, the $U$ of the first control group is stochastically lower than the treated group's and that of the second stochastically higher; and $Y(0)$ is stochastically increasing in $U$. Then the comparison with the first group overstates the effect and the comparison with the second understates it (see Rosenbaum 1987, p. 300).

In words: bracketing gives an interval, not a sign, and the interval may include zero. The decisive step is the sign assumption A3, which cannot be tested from these two groups of data: (iii) can only tell us that the two biases differ, not that they lie on opposite sides of zero. A3 has a justification only if the control groups are chosen so that they lie on the two sides of the treated group in the suspected $U$. For Nova, decliners usually sit at the weaker end of management capability, so their direction is easy to argue; the direction of the not-offered depends on how offers are ordered. If offers follow a schedule unrelated to sales, this group mixes merchants who would have adopted with merchants who would have declined, so its management capability is still lower than the adopters', and its bias has the same sign as the decliners', only smaller; only if offers favor merchants with lower $Y(0)$, and this gap in untreated outcomes outweighs the gap in management capability, does the group fall on the other side (variant B of Section 6.5 is built this way), and that must be argued separately. Rosenbaum (1987, p. 300) points out, in an example about the Advanced Placement program, that those who refused to take part and those who were not offered a place may both have lower motivation to learn than the participants, so the two groups are biased in the same direction and bracketing fails. Pooling the two control groups is no remedy either: at each value of $X$ the pooled bias is the weighted average of the two groups' biases, with weights equal to the two groups' shares among the controls at that value; how much cancels depends on group sizes the researcher does not control, and the pooled estimate in Section 6.5 still misses the truth.

### 3.4 Rosenbaum Bounds

In matched observational studies, Rosenbaum uses $\Gamma$ to denote how much the treatment odds of two observably identical units can differ at most because of unobserved factors. $\Gamma=1$ corresponds to no hidden bias; as $\Gamma$ grows, the randomization-based p-value bounds widen. This directly answers "how much hidden selection would make the significance disappear," but it mainly targets sharp-null testing and is not equivalent to effect-size bounds. The matching estimates of Chapter 17 rest on the CIA, and $\Gamma$ measures exactly how wrong the CIA may be within a pair of merchants.

::: {.assumption}
**A4 (Rosenbaum's sensitivity model)** Write $e(x, u) \equiv \Pr(D_i = 1 \mid X_i = x, U_i = u)$. Given $(X_i, U_i)$, $D_i$ is independent of $\big(Y_i(1), Y_i(0)\big)$: $U$ captures all hidden bias. Units are paired on $X$, each pair contains exactly one treated unit, and assignments are independent across pairs; at the same $x$, for any two values $u$ and $u'$,

$$\frac{1}{\Gamma} \leq \frac{e(x, u)\,\big(1 - e(x, u')\big)}{e(x, u')\,\big(1 - e(x, u)\big)} \leq \Gamma, \qquad \Gamma \geq 1.$$
:::

::: {.theorem}
**Theorem 4 (upper bound on the sign-test p-value under $\Gamma$; derived in this chapter)** Under A4 and the sharp null ($Y_i(1) = Y_i(0)$ for every unit), let $n$ be the number of pairs with a nonzero within-pair difference and $n_+$ the number of pairs in which the treated unit has the higher outcome. For any integer $s$,

$$\Pr(n_+ \geq s) \leq \Pr\Big(\mathrm{Bin}\big(n, \tfrac{\Gamma}{1+\Gamma}\big) \geq s\Big).$$

When $\Gamma = 1$ the right-hand side is exactly the sign-test p-value. To test a constant effect $\tau_0$, subtract $\tau_0$ from each pair's difference and use the same bound.
:::

The proof sketch has three steps. Step one: under the sharp null, the outcomes of the two units in each pair do not depend on which one is treated, so the absolute difference is fixed, and its sign depends only on whether the unit with the higher outcome is the treated one. Step two: write $e_i = e(x, u_i)$; given that a pair $(i, j)$ contains exactly one treated unit, the conditional probability that it is unit $i$ is $e_i(1-e_j)/\big(e_i(1-e_j) + e_j(1-e_i)\big)$, a function of the ratio of the two odds; by the independence in A4 it does not change with the two units' outcomes, and by the inequality in A4 it lies in $[1/(1+\Gamma), \Gamma/(1+\Gamma)]$. Step three: pairs are independent, so $n_+$ is a sum of $n$ independent Bernoulli variables, each with success probability at most $\Gamma/(1+\Gamma)$; coupling them through one common set of uniform random numbers shows that $n_+$ is stochastically smaller than $\mathrm{Bin}(n, \Gamma/(1+\Gamma))$, so its tail probability is bounded above. The sensitivity model is due to Rosenbaum (2002); the sign-test version here is derived in this chapter, whereas Rosenbaum's book usually works with the more efficient signed-rank test.

In words: $\Gamma$ constrains only the ratio of the treatment odds of the two units in a pair; it says nothing directly about how much $U$ affects the outcome. The upper bound corresponds to the worst case, in which $U$ pushes exactly the unit with the higher outcome in each pair toward treatment. The value $\Gamma = 2$ means that for two merchants in a pair that look the same, given that exactly one of them adopts, the probability that it is a particular one can be as high as two thirds rather than one half. The $\Gamma$ at which the upper bound just reaches the significance level is written $\Gamma_{\mathrm{bd}}$; it is the breakdown value of the test, and the further the observed share of positive differences is from one half, the larger $\Gamma_{\mathrm{bd}}$. If the log-odds of treatment are linear in $U$ and $U$ is unbounded (as in Nova), no finite $\Gamma$ can hold for every pair, so the simulation has no number that could be called "the true $\Gamma$"; what one can do is compare $\Gamma_{\mathrm{bd}}$ with the distribution of within-pair odds ratios and with the effect of observed covariates on the odds, and these are comparisons, not evidence. Compare Section 2.3: the partial $R^2$ form leaves one parameter for the treatment side and one for the outcome side, whereas $\Gamma$ parameterizes only the treatment side and takes the worst case on the outcome side, so confounding of the same strength looks more destructive under $\Gamma$. The two kinds of bound cannot be converted into each other, but both answer the same question.

### 3.5 Manski Bounds and Lee Bounds

When outcomes go missing after random assignment, a complete-case comparison compares only samples that the treatment has already changed. We keep the notation of Section 3.8 of Chapter 18: $R_i(d)$ indicates whether the outcome is recorded under treatment status $d$, $R_i = R_i(D_i)$, the recording rate is $q_d = \Pr(R_i = 1 \mid D_i = d)$, and the mean outcome of recorded units is $m_d = \mathbb{E}[Y_i \mid D_i = d, R_i = 1]$.

::: {.assumption}
**A5 (random assignment and monotone selection)** (a) $D_i$ is independent of $\big(Y_i(1), Y_i(0), R_i(1), R_i(0)\big)$. (b) $R_i(1) \geq R_i(0)$ for every unit: the treatment can keep some units in the sample but makes no unit leave it; $q_0 > 0$.
:::

::: {.theorem}
**Theorem 5 (worst-case bounds and Lee bounds)** (i) If A5(a) holds and the outcome lies in a known interval $[y_{\min}, y_{\max}]$, then

$$\begin{aligned}
&\mathbb{E}[Y_i(d)] \in \big[\,q_d m_d + (1 - q_d)\,y_{\min}, \\
&\qquad q_d m_d + (1 - q_d)\,y_{\max}\,\big],
\end{aligned}$$

and the width for group $d$ is $(y_{\max} - y_{\min})(1 - q_d)$; for the effect $\mathbb{E}[Y_i(1) - Y_i(0)]$, the bounds $[\tau_L^{\mathrm{M}}, \tau_U^{\mathrm{M}}]$ are obtained by subtracting the bounds of the two groups, and their width is the sum of the two groups' widths (see Manski 1990, p. 320, equations (3) to (5)). (ii) If A5 holds, $q_1 > q_0$, and the outcome is continuous, write $\pi_{\mathrm{trim}} = (q_1 - q_0)/q_1$ and let $y_p$ be the $p$ quantile of the outcomes of recorded treated units; then the effect on the always-recorded units (also called always-observed), $\mathbb{E}[Y_i(1) - Y_i(0) \mid R_i(1) = R_i(0) = 1]$, lies between

$$\begin{aligned}
&\tau_L^{\mathrm{Lee}} = \mathbb{E}[Y_i \mid D_i = 1, R_i = 1, Y_i \leq y_{1-\pi_{\mathrm{trim}}}] \\
&\qquad - m_0, \\
&\tau_U^{\mathrm{Lee}} = \mathbb{E}[Y_i \mid D_i = 1, R_i = 1, Y_i \geq y_{\pi_{\mathrm{trim}}}] \\
&\qquad - m_0
\end{aligned}$$

and neither bound can be tightened further (see the trimming bounds of Lee 2009).
:::

The proof sketch runs as follows. (i) By A5(a), $\mathbb{E}[Y_i(d)] = \mathbb{E}[Y_i(d) \mid D_i = d] = q_d m_d + (1-q_d)\,\mathbb{E}[Y_i(d) \mid D_i = d, R_i = 0]$; the last term is unobserved, and all we know is that it lies in $[y_{\min}, y_{\max}]$; the lower bound on the effect is the treated group's lower bound minus the control group's upper bound, and the upper bound is the other way round. Manski's paper addresses treatment selection: for those who did not receive a treatment, the outcome under that treatment is unobserved; here what is unobserved is the outcome of the missing units, and the reasoning is the same. (ii) By monotonicity, $R_i(0) = 1$ implies $R_i(1) = 1$, so the recorded units of the control group are exactly always-recorded units, and by A5(a) their mean is this subgroup's $\mathbb{E}[Y_i(0)]$. The recorded units of the treated group also include units recorded only because of the treatment, and the always-recorded make up a share $q_0/q_1 = 1 - \pi_{\mathrm{trim}}$ of them. We cannot tell who these units are, and the worst case puts them at one end of the outcome distribution, so the treated group's observed outcomes are trimmed by $\pi_{\mathrm{trim}}$: trimming the upper tail gives the lower bound, and trimming the lower tail gives the upper bound. When the outcome is continuous, both extremes are compatible with the data, so the bounds are sharp.

In words: the IPW or imputation mentioned in Section 3.8 of Chapter 18 requires missingness to be unrelated to the outcome (given covariates); neither of these bounds does. Manski bounds make no assumption at all about who goes missing; the price is that the outcome must be bounded, and each group's width grows linearly in its missing share; the two widths add up, often to a set wide enough to include zero. Lee bounds buy a much narrower set with monotone selection, and they also change the target: they bound the effect on the always-recorded, which in general differs from the average effect; the two are necessarily equal when the effect is the same for every unit. Monotonicity is not a free assumption; when a platform treatment can make some users stay while others leave, simple trimming loses its guarantee. The design-stage comparison of the two groups' recording rates in Section 3.8 of Chapter 18 is exactly the $q_1$ and $q_0$ here: their difference determines how much is trimmed. In the world of Section 6.6, $q_1 = 0.866$ and $q_0 = 0.697$, so about one fifth ($\pi_{\mathrm{trim}} = 0.196$) of the recorded treated merchants are stores that stay open only because of the assistant; Lee bounds imagine this fifth to be the worst slice and then the best slice, and see how the rest compares with the control group. The ordering of $q_1$ and $q_0$ only decides which group is trimmed; monotonicity itself cannot be tested from $(Y_i, R_i, D_i)$: if flows in both directions coexist and the net flow happens to be positive, the data look just like monotone selection.

### 3.6 Oster's $\delta$ and the Robustness Value

A coefficient that barely moves when controls are added is often read as "omitted variables are not much of a problem." The movement of the coefficient must be read against the movement of $R^2$: adding or dropping a control that explains almost nothing of the outcome will not move the coefficient (see Oster 2019, p. 189). Call the regressions without and with the observed covariates the short and the long regression, with treatment coefficients and $R^2$ of $\hat\tau^{\mathrm{short}}$, $R^2_{\mathrm{short}}$ and $\hat\tau^{\mathrm{long}}$, $R^2_{\mathrm{long}}$. The $\delta$ here is a proportion, not a discount factor. The idea of proportional selection goes back to Altonji, Elder and Taber (2005).

::: {.assumption}
**A6 (proportional selection; Oster 2019, §3.1)** $Y_i = \tau D_i + W_{1i} + W_{2i} + \varepsilon_i$, where $W_{1i}$ is a linear combination of the observed controls and $W_{2i}$ is the unobserved part; $W_1$ and $W_2$ are uncorrelated, $\varepsilon_i$ is uncorrelated with each of $D_i$, $W_{1i}$, and $W_{2i}$; and the sample is independent and identically distributed. The proportion $\delta$ is defined by

$$\begin{aligned}
&\delta\,\frac{\sigma_{1D}}{\sigma_1^2} = \frac{\sigma_{2D}}{\sigma_2^2}, \\
&\sigma_{jD} = \mathrm{Cov}(W_{ji}, D_i),\quad \sigma_j^2 = \mathrm{Var}(W_{ji})
\end{aligned}$$

and $R^2_{\max}$ is what the regression of $Y$ on $D$, the observed controls, and $W_2$ attains as its population $R^2$.
:::

This equation holds for some $\delta$ in any case; the substantive assumption is the value or range the researcher assigns to $\delta$ and $R^2_{\max}$. The structural conditions also need checking: Nova has a single observed control, $W_1 = 0.45x$ and $W_2 = 0.65u$ are independent of each other, and so are the errors, so the structural part of A6 holds by construction and only the judgment about the values of $\delta$ and $R^2_{\max}$ remains; in real research, the condition that the observed and unobserved parts are uncorrelated itself needs an argument.

::: {.theorem}
**Theorem 6 ($\delta_{\mathrm{bd}}$ and the robustness value; (i) and (ii) from Oster 2019, pp. 192-194)** Under A6:

(i) Given $R^2_{\max}$, for any target value $\tau_0$ there is exactly one $\delta$ with $\tau = \tau_0$; Proposition 3 gives a closed-form estimator of it from $\hat\tau^{\mathrm{short}}$, $\hat\tau^{\mathrm{long}}$, $R^2_{\mathrm{short}}$, $R^2_{\mathrm{long}}$, $R^2_{\max}$, $\mathrm{Var}(Y)$, $\mathrm{Var}(D)$, and the residual variance from regressing $D$ on the observed controls, and proves that it converges in probability. Taking $\tau_0 = 0$ gives $\delta_{\mathrm{bd}}$.

(ii) The commonly used approximation is

$$\begin{aligned}
&\tau_{\mathrm{adj}}(\delta, R^2_{\max}) \approx \hat\tau^{\mathrm{long}} \\
&\qquad - \delta\,\big(\hat\tau^{\mathrm{short}} - \hat\tau^{\mathrm{long}}\big)\,\frac{R^2_{\max} - R^2_{\mathrm{long}}}{R^2_{\mathrm{long}} - R^2_{\mathrm{short}}},
\end{aligned}$$

and setting it to zero gives the approximation of $\delta_{\mathrm{bd}}$, $\hat\tau^{\mathrm{long}}(R^2_{\mathrm{long}} - R^2_{\mathrm{short}})/\big[(\hat\tau^{\mathrm{short}} - \hat\tau^{\mathrm{long}})(R^2_{\max} - R^2_{\mathrm{long}})\big]$.

(iii) Choosing $R^2_{\max}$ amounts to choosing how much of the outcome $W_2$ explains, as a partial $R^2$:

$$R^2_{Y\sim W_2\mid D,X} = \frac{R^2_{\max} - R^2_{\mathrm{long}}}{1 - R^2_{\mathrm{long}}}.$$

At $\delta = \delta_{\mathrm{bd}}$ we have $\tau = 0$, and $W_2$ has its two partial $R^2$ on the zero contour of Theorem 2 (iii), at the height given by the expression above; $\mathrm{RV}$ is where the same contour meets the diagonal.
:::

The proof sketch runs as follows. (i) Oster's Proposition 2 writes the bias of the long regression, $\nu = \hat\tau^{\mathrm{long}} - \tau$, as a root of a cubic equation $f(\nu) = 0$ whose coefficients are linear in $\delta$; substituting $\nu = \hat\tau^{\mathrm{long}} - \tau_0$ and solving this linear equation gives $\delta$; uniqueness follows from linearity, and consistency from the consistency of each input (see Oster 2019, p. 194). (ii) comes about in two steps. Under two restrictions, $\delta = 1$ and proportional relative contributions of each observed control to the treatment and to the outcome (this second restriction holds automatically when there is only one control), the formula at $\delta = 1$ is a consistent estimator (Proposition 1 of the paper, p. 192); only extrapolating it linearly in $\delta$ to $\delta \neq 1$ makes it an approximation (p. 193), and the author states plainly that it should not be used directly as an estimator; its value is that it can be computed from the numbers on a regression table alone. (iii) The first expression is the definition of the partial $R^2$: the share by which the residual variance of the outcome falls when $W_2$ is added (see Cinelli and Hazlett 2020, §6.3, equation (26)). Under A6 the regression including $W_2$ recovers $\tau$, and when $\tau = 0$ the naive estimate is all bias, so by Theorem 1 and Theorem 2 (iii) this pair of partial $R^2$ lies on the zero contour.

In words: the intuition of the approximation is proportional extrapolation. The observed covariates move the coefficient from $\hat\tau^{\mathrm{short}}$ to $\hat\tau^{\mathrm{long}}$ and at the same time raise $R^2$ from $R^2_{\mathrm{short}}$ to $R^2_{\mathrm{long}}$; with $\delta = 1$, the unobserved part is assumed to keep pushing at the same "coefficient movement per unit of $R^2$" until $R^2$ reaches $R^2_{\max}$. In Nova, $x$ moves the coefficient by 0.210 and raises $R^2$ by 0.103, and the higher $R^2_{\max}$ is set, the further the extrapolation goes. The quantities $\delta_{\mathrm{bd}}$ and $\mathrm{RV}$ are two breakdown points of the same omitted-variable problem. $\mathrm{RV}$ needs neither $R^2_{\max}$ nor a comparison with observed covariates; $\delta_{\mathrm{bd}}$ needs both, and it changes sharply with $R^2_{\max}$. Nor is $\delta$ simply "how strongly the unobserved factors act on the treatment relative to the observed ones": its definition multiplies in the loadings of each set of factors on the outcome, so $\delta$ can differ from one even when the two sets act equally on the treatment (see Cinelli and Hazlett 2020, §6.3, equation (27)). The two common defaults are both judgments: $\delta = 1$ as an upper bound (see Oster 2019, p. 188), and $R^2_{\max} = 1.3\,R^2_{\mathrm{long}}$, an empirical value chosen so that ninety percent of results from randomized experiments stay robust (see Oster 2019, p. 189); neither is a property of the question under study. A report must state whether it uses the approximation or Proposition 3, which differ greatly in Nova (Section 6.8).

### 3.7 Sensitivity of the IV Exclusion Restriction

The exclusion restriction of Chapter 20 requires the instrument to affect the outcome only through the treatment. Let $Y_i = \tau D_i + \beta_Z Z_i + X_i'\beta + \varepsilon_i$, where $\beta_Z$ is the direct effect of the instrument, so the exclusion restriction is $\beta_Z = 0$. If an instrument satisfies the exclusion restriction only approximately (plausibly exogenous), $\beta_Z$ can be allowed to vary within a set $\mathcal{B}_Z$.

::: {.assumption}
**A7 (direct effect within a known set; Conley, Hansen and Rossi 2012, §III.A)** $Z_i$ is uncorrelated with $\varepsilon_i$, and the first-stage coefficient $\pi \neq 0$; the direct effect $\beta_Z$ lies in a bounded set $\mathcal{B}_Z$ specified by the researcher.
:::

::: {.theorem}
**Theorem 7 (sensitivity of the exclusion restriction: a union of intervals; (ii) from Conley, Hansen and Rossi 2012, p. 262, equation (6))** Under A7, let $\hat\tau(b)$ and $\mathrm{CI}(b)$ denote the 2SLS estimate and interval obtained by using $Y_i - bZ_i$ as the outcome and $Z_i$ as the instrument, controlling for $X_i$, the interval being at level $1-\alpha$. (i) In the just-identified case $\hat\tau(b) = \hat\tau(0) - b/\hat\pi$, where $\hat\pi$ is the first-stage coefficient controlling for $X$. (ii) $\bigcup_{b \in \mathcal{B}_Z} \mathrm{CI}(b)$ covers $\tau$ with asymptotic probability no less than $1-\alpha$. (iii) When $\mathcal{B}_Z = [b_L, b_U]$, both the lower and the upper end of the union are attained at the two end points $b_L$ and $b_U$.
:::

The proof sketch runs as follows. (i) Let $\tilde Z$ be the residual from regressing $Z$ on $X$; the just-identified 2SLS is $\widehat{\mathrm{Cov}}(\tilde Z, Y - bZ)/\widehat{\mathrm{Cov}}(\tilde Z, D)$; because $\widehat{\mathrm{Cov}}(\tilde Z, Z) = \widehat{\mathrm{Var}}(\tilde Z)$, subtracting $bZ$ moves the estimate by $b\,\widehat{\mathrm{Var}}(\tilde Z)/\widehat{\mathrm{Cov}}(\tilde Z, D) = b/\hat\pi$. (ii) When $b$ takes the true value $\beta_Z$, $Y - bZ$ satisfies the exclusion restriction and $\mathrm{CI}(\beta_Z)$ has asymptotic coverage $1-\alpha$; since $\beta_Z \in \mathcal{B}_Z$, the union contains $\mathrm{CI}(\beta_Z)$. (iii) The estimated coefficient is linear in $b$, the residuals are also affine functions of $b$, and the standard error is proportional to the length of the residual vector and is therefore a convex function of $b$; the lower end of the interval, linear minus convex, is concave, and its minimum over an interval is attained at an end point; the upper end is analogous.

In words: a direct effect $b$ shifts 2SLS by $b/\pi$. The model writes $\tau$ and $\beta_Z$ as constants, and the simulation of this chapter also has a constant effect; when effects vary across units, the estimand of 2SLS is discussed in Chapter 20, and this theorem would have to be restated for that estimand. The two reduced forms make it more transparent: the total effect of the instrument on the outcome is $\tau\pi + \beta_Z$, and 2SLS divides it by the first stage $\pi$, which gives $\tau + \beta_Z/\pi$. The weaker the first stage, the larger the bias caused by a direct effect of the same size, so weak instruments are especially fragile to small departures from the exclusion restriction (see Conley, Hansen and Rossi 2012, p. 261). The union is a confidence set, not an identified set: its population counterpart is $\{\tau(b) : b \in \mathcal{B}_Z\}$, and the union adds sampling error on top of that, so its coverage is conservative. The key step is choosing $\mathcal{B}_Z$: the direction often comes from the institution (for example, the instrument can only help the outcome, $b \geq 0$), and the size from a judgment about the magnitude of the direct channel; if it is chosen too narrowly, the union can still miss the truth (Section 6.9). The smallest range at which the union just includes zero is the breakdown value of the exclusion restriction. The paper offers three further approaches, all of which treat $\beta_Z$ as a random variable with a prior distribution: take the union of intervals weighted by the prior, use a large-sample approximation, or carry out full Bayesian inference; the intervals are narrower, at the price of believing the shape of the prior (see Conley, Hansen and Rossi 2012, pp. 261-262).

### 3.8 Honest DiD Sensitivity

Section 6.9 of Chapter 21 has already applied the two restrictions of Rambachan and Roth, smoothness (SD) and relative magnitudes (RM), to Kestrel and read off their breakdown values (see Rambachan and Roth 2023). The two correspond to the two failure mechanisms named in Section 3.9 of this chapter: SD's $M$ bounds the curvature of the counterfactual trend difference and guards against a smoothly evolving long-run trend; RM's $\bar M$ takes the largest period-to-period change in the pre-period as its unit and guards against post-treatment shocks of the same order. The counterpart of the robustness value in Section 2.3 of this chapter is the breakdown $\bar M$, except that it refers to the robust interval rather than the point estimate and is calibrated on noisy pre-period estimates rather than on observed covariates. The runs in Section 6.9 of Chapter 21 can be read side by side with Section 6 of this chapter.

### 3.9 The Sensitivity Parameter Must Correspond to a Specific Failure Mechanism

A generic $B$ can show how the identified set expands, but a substantive analysis must also connect $B$ back to an institutional mechanism. For AI adoption, hidden management quality affects the treatment odds and the outcome residual, which corresponds to partial $R^2$, $\Gamma$, and $\delta$; for DiD, the departure comes from curvature in the trend difference (SD) or from shocks of pre-period size (RM, Section 3.8); for IV, the departure comes from the instrument's direct effect on the outcome (Section 3.7); for attrition, the departure comes from treatment-induced selection (Section 3.5). The four cannot share a single phrase like "allow $10\%$ bias." A better way to report is to write down the causal path that violates the assumption first, then choose the sensitivity parameter that corresponds to that path, and calibrate it in observed benchmarks or institutionally interpretable units. If the parameter has no real-world meaning, the reader cannot judge whether the breakdown value is plausible.

Whether zero enters the interval is not the only decision threshold either. A platform might launch only when the effect exceeds the implementation cost, and a regulator might care whether harm exceeds a tolerated ceiling. Let $c$ be the policy threshold; you should report how far assumptions have to loosen before the lower bound falls below $c$, rather than only asking when the p-value exceeds $0.05$. An effect that is statistically always positive but drops below the economically meaningful threshold $c$ under a tiny departure still leaves the policy conclusion fragile; conversely, an effect whose confidence set includes zero but whose plausible sensitivity region mostly supports enormous gains should not be dismissed as simply "null." Take Nova, and suppose the platform finds a launch worthwhile only if the effect on log sales exceeds 0.1. The intervals for the adjusted estimates count the sampling error in the strength of $x$ (Section 6.3). With confounding at 1 times the strength of $x$, the lower end of the interval is 0.39, above the threshold. At 2 times the adjusted estimate is 0.174, also above the threshold, but the lower end of the interval is 0.09, below the threshold, so an effect too small to justify a launch cannot be ruled out. At 3 times the estimate is already negative. So the launch decision withstands confounding at 1 times the strength of $x$, is not settled at 2 times, and does not hold at 3 times; the debate moves from "significant or not" to "could the omitted management capability be twice as strong as baseline performance?", and that is a question domain knowledge can answer.

To summarize this section: falsification tests detect bias but do not measure it, and passing them does not prove the assumption; bracketing with a second control group rests on the untestable assumption that the two groups' biases have opposite signs; $\Gamma$ constrains the within-pair treatment odds, Lee bounds rest on monotone selection and refer only to the always-recorded, $\delta_{\mathrm{bd}}$ depends on the choice of $R^2_{\max}$, and the union of IV intervals depends on the choice of $\mathcal{B}_Z$; every parameter must be tied back to a specific failure mechanism.

## 4 Estimation: Turning the Sensitivity Parameter into Results

### 4.1 OVB Contour and the Extreme Scenario

For each pair $(R^2_{D\sim U\mid X},R^2_{Y\sim U\mid D,X})$, compute the adjusted estimate and draw a contour rather than reporting a single robustness value. The plot shows how the conclusion changes as the confounder predicts treatment or outcome more strongly; the zero contour is the curve of Theorem 2 (iii), and $\mathrm{RV}$ is where it meets the diagonal. Another plot fixes $R^2_{Y\sim U\mid D,X}$ at 100%, 75%, and 50% and draws the adjusted estimate as a function of $R^2_{D\sim U\mid X}$: if a confounder that explains most of the outcome's residual variance must also predict the treatment strongly before it overturns the conclusion, the conclusion holds up even in this extreme scenario (see Cinelli and Hazlett 2020, §5.3). The points where the three curves cross zero are the values of Theorem 2 (iii) at the three heights.

### 4.2 Benchmarks: Bounds as Multiples of an Observed Covariate

Comparing the sensitivity parameter against the strength of an observed covariate is more meaningful than debating $R^2=0.1$ out of thin air. But it has to be done correctly. Let $X_j$ be the benchmark covariate and $X_{-j}$ the remaining covariates, with $U$ uncorrelated with $X$ (or take only the part of $U$ that $X$ cannot explain linearly); suppose that the explanatory power of $U$ for the treatment and for the outcome is, relative to $X_j$, $k_D$ times and $k_Y$ times respectively:

$$k_D = \frac{R^2_{D\sim U\mid X_{-j}}}{R^2_{D\sim X_j\mid X_{-j}}},\qquad k_Y = \frac{R^2_{Y\sim U\mid X_{-j},D}}{R^2_{Y\sim X_j\mid X_{-j},D}}.$$

From these it follows that

$$\begin{aligned}
&R^2_{D\sim U\mid X} = k_D\,\frac{R^2_{D\sim X_j\mid X_{-j}}}{1 - R^2_{D\sim X_j\mid X_{-j}}}, \\
&R^2_{Y\sim U\mid D,X} \leq \xi^2\,\frac{R^2_{Y\sim X_j\mid X_{-j},D}}{1 - R^2_{Y\sim X_j\mid X_{-j},D}},
\end{aligned}$$

where $\xi = \big(\sqrt{k_Y} + f_{k_D} f_{D\sim X_j\mid X_{-j}}\big)\big/\sqrt{1 - f_{k_D}^2 f_{D\sim X_j\mid X_{-j}}^2}$, $f^2_{k_D} = k_D R^2_{D\sim X_j\mid X_{-j}}/(1 - k_D R^2_{D\sim X_j\mid X_{-j}})$, and $f^2_{D\sim X_j\mid X_{-j}} = R^2_{D\sim X_j\mid X_{-j}}/(1 - R^2_{D\sim X_j\mid X_{-j}})$; the second relation can hold with equality, and substituting it into Theorem 1 gives the largest bias that a confounder "$k$ times as strong as $X_j$" can cause (see Cinelli and Hazlett 2020, §4.4, equations (21) and (22), and supplement B, equation (84)).

Taking $X_j$'s own pair of partial $R^2$ and plotting it on the contour plot is a common but wrong shortcut. The shortcut differs from the correct bound in two ways, and both come from the expressions above: a partial $R^2$ must first be converted to $R^2/(1-R^2)$; more importantly, conditioning on $D$ opens a collider association between $X_j$ and $U$, so $\xi^2 \geq k_Y$, and the bound on the outcome side is larger than simply multiplying by $k_Y$. The stronger the relation between $X_j$ and the treatment, and the larger the multiple, the more misleading the shortcut (see Cinelli and Hazlett 2020, §6.2).

A benchmark is a comparison, not an upper bound. "An unobserved variable cannot be stronger than the strongest observed variable" is not a theorem. Observed covariates are often finely measured, while the management quality, demand shock, or algorithmic targeting score that is truly omitted may strongly predict both treatment and outcome. Nova has a single observed covariate, which is therefore also the strongest; yet the true $U$ in the simulation is about 1.7 times as strong on the treatment side and about 2.5 times as strong on the outcome side (Section 6.3). A better report gives several benchmarks: the single strongest covariate, a group of theoretically relevant covariates, and the change in the treatment coefficient after removing a particular group of variables. A benchmark must have substantive relevance in advance; you cannot just pick the weak variable that makes the result look robust. If the conclusion holds only when unobserved confounding is weaker than a very weak demographic variable, then the robustness value, even if nonzero, lacks persuasive force. Conversely, if you would need a confounder that predicts both treatment and outcome more strongly than the complete pre-treatment performance history, the conclusion is more credible.

### 4.3 Identified-Set Curve

Increase the allowed absolute bias $B$ continuously from zero and report the lower and upper bounds. Rather than a single threshold, the whole curve lets the reader use their own domain judgment to choose a reasonable $B$. In the setting of Section 2.4 this curve consists of two straight lines with slopes plus and minus one and carries no new information in itself; its value lies in handing the judgment "which $B$?" explicitly to the reader. Using Theorem 1 to translate $B$ into two partial $R^2$ turns the object of the reader's judgment from an abstract bias into strengths that can be compared with observed covariates.

### 4.4 Negative-Control Estimate and Reporting Two Control Groups

The negative-control coefficient should be paired with the same specification, sample, and inference. If it is clearly nonzero, the main result cannot just note in an appendix that the placebo failed; it should explain which kind of bias the coefficient corresponds to and use its strength for sensitivity calibration. When a placebo interval covers zero, report its width as well: how large a bias it can rule out is the information this test carries. When a simulation illustrates a test, the single-sample result should sit next to the pass rate under Monte Carlo; otherwise the reader cannot tell "the method works" from "this draw was lucky." With two control groups, report separately the estimates obtained with control group I and with control group II, $\hat\tau_{\mathrm{I}}$ and $\hat\tau_{\mathrm{II}}$ (the estimates of $\Delta_{\mathrm{I}}$ and $\Delta_{\mathrm{II}}$), and the difference between the two control groups after adjusting for $X$, and state what justifies the signs in A3; do not pool the two groups into one estimate and present that as the conclusion. Differencing with a lagged outcome (the idea of Chapter 21) removes only the part of the $U$ loading common to the two periods; when the loadings differ, part of the bias remains. All these estimates belong in the same table, side by side with the main estimate, rather than scattered across appendices, each passing on its own.

### 4.5 Inference over Bounds

Estimated bounds also carry sampling uncertainty. You cannot treat the sample lower bound as a known constant. Suppose the estimates of the two end points of the identified set $[\tau_L, \tau_U]$ are approximately normal, with standard errors $\sigma_L$ and $\sigma_U$. Two targets must be distinguished. Covering the whole identified set: take $[\hat\tau_L - z\sigma_L, \hat\tau_U + z\sigma_U]$ with $z$ the two-sided critical value; each end misses with probability at most $\alpha/2$, so together the coverage is at least $1-\alpha$. Covering the true parameter within the set: the true parameter is a single point, and when the set is wide it can be close to at most one end, while the other end almost never errs, so a one-sided critical value at each end suffices. Suppose the errors at the two ends are perfectly correlated (the case with the lowest coverage), $\sigma_L = \sigma_U = \sigma$ (the larger one when they differ), and the width is $w = \tau_U - \tau_L$; using the critical value $\bar z$ at both ends, the coverage when the parameter is at the lower end is $\Phi(\bar z + w/\sigma) - \Phi(-\bar z)$; setting this equal to $1-\alpha$ and solving gives $\bar z$; when $w = 0$, $\bar z$ returns to the two-sided value, and when $w/\sigma$ is large, $\bar z$ tends to the one-sided value. The idea of this interval goes back to Imbens and Manski (2004), and Chapter 32 returns to this distinction under moment inequalities.

For Nova's Lee bounds (Section 6.6), the bootstrap standard errors of the end points are 0.033 and 0.032; the set is 0.737 wide, more than twenty times the standard errors, so the critical value is the one-sided value $\bar z = 1.645$; the 95% interval for the parameter is $[-0.349, 0.495]$, and the 95% interval for the whole set is $[-0.360, 0.505]$. With three other sets of bootstrap seeds, both standard errors stay between 0.031 and 0.033. In practice one can also use the bootstrap or moment-inequality inference. Whichever is used, the identified set must be kept apart from the confidence region: the former is a population object that expresses assumption uncertainty; the latter adds sampling error around it. The union of intervals in Section 3.7 belongs to the latter.

### 4.6 Sensitivity Analysis Must Match the Research Design

There is no universal "robustness check" for every identification threat. Different designs rest on different core counterfactuals, so the sensitivity parameter should differ too.

| Research design | Core threat | Appropriate sensitivity target | Question it cannot answer |
|---|---|---|---|
| Selection on observables | Unobserved confounding | partial $R^2$, Rosenbaum $\Gamma$, Oster $\delta$ | treatment versions |
| IV | exclusion, monotonicity | direct-effect bounds, defier share | outcome mismeasurement |
| DiD | differential trend | relative-magnitude or smoothness bound | spillover contamination |
| RDD | manipulation, functional form | donut, bandwidth, bounded sorting | extrapolation beyond the cutoff |
| Attrition | selective observation | Lee bounds, worst-case bounds | construct validity |
| Marketplace experiment | interference | exposure mapping, saturation curve | long-run equilibrium stability |

Lining up many unrelated specifications in a robustness table is not the same as doing sensitivity analysis on the key assumption. A coefficient that stays significant under twenty sets of controls still cannot answer how strong an unobserved confounder would have to be to overturn the conclusion; likewise, changing the bandwidth cannot diagnose the parallel trends of a DiD.

### 4.7 A Minimal Reporting Table

For sensitivity analysis to become routine, the reporting format has to be fixed, so that readers can compare across papers (see Cinelli and Hazlett 2020, §5.1). For a regression under selection on observables, the minimal reporting table includes at least: the estimate and its standard error; $R^2_{Y\sim D\mid X}$, which is also the answer to the extreme scenario; $\mathrm{RV}$ and $\mathrm{RV}_\alpha$; bounds benchmarked at 1, 2, and 3 times the strongest observed covariate, with adjusted estimates and intervals; one contour plot and one extreme-scenario plot. The strength of the benchmark covariate is itself an estimate, so the intervals at the three multiples should count the sampling error in that strength, for example with a bootstrap (Section 6.3). When the design offers other circumstantial evidence, add: the placebo estimate and interval; the estimates from the two control groups and their difference; the breakdown values that correspond to the design, such as $\Gamma_{\mathrm{bd}}$, the value of $R^2_{\max}$ and the algorithm together with $\delta_{\mathrm{bd}}$, the range of $\beta_Z$ and the union, and the Lee and Manski sets with their confidence intervals. Section 6.10 gives this table for Nova. The table is read by translating each breakdown value into a sentence about the institution: overturning the conclusion requires an omitted factor so many times stronger than the strongest observed covariate, requires the adoption odds of two merchants in a pair to differ by so many times, requires the phone call itself to bring so large a direct effect on sales. Readers can judge how credible such sentences are; they cannot judge the word "robust." No entry in the table says that the conclusion is true; every entry says what it would take to make it false.

### 4.8 From Effect Robustness to Policy-Loss Robustness

Following Section 3.9, let the net benefit of implementing the policy be

$$\Pi(\tau)=N_{\mathrm{aff}}\tau-C,$$

where $N_{\mathrm{aff}}$ is the scale of those affected and $C$ is the deployment and opportunity cost. If, under the sensitivity parameter $\eta$, $\tau\in[\tau_L(\eta),\tau_U(\eta)]$, then robust decisions come in three kinds: when $N_{\mathrm{aff}}\tau_L-C>0$, implementing still dominates under the given departure; when $N_{\mathrm{aff}}\tau_U-C<0$, not implementing still dominates; and the remaining region shows that identification uncertainty is enough to change the decision. A small effect that is statistically "still positive" may not be enough to cover the deployment cost; an effect whose interval straddles zero may still be worth piloting when the deployment cost is very low and the downside is bounded. A high-standard empirical report should present both the statistical breakdown frontier and the policy frontier, and state transparently where the cost, scale, and loss function come from.

## 5 Anchor Papers

### 5.1 Cinelli and Hazlett (2020)

::: {.case}
Paper: "Making Sense of Sensitivity: Extending Omitted Variable Bias," Journal of the Royal Statistical Society: Series B.

Method: rewrites omitted-variable bias in linear regression using partial $R^2$; proposes the robustness value, formal bounds benchmarked on observed covariates, and an extreme-scenario analysis; and recommends reporting them routinely with regression tables.

Data: the main example is the effect of exposure to violence on attitudes toward peace in the Darfur conflict in Sudan, with gender as the benchmark covariate.

Result: the researcher can compute the minimum confounding strength needed to overturn the conclusion without ever observing $U$; the informal benchmarking practice can lead to wrong conclusions even when the judgment about the relative strength of $U$ and $X_j$ is correct.

Limitation: the results are tied to a specific linear projection and sensitivity parameterization; they do not prove that a given strength is impossible in a specific institution.
:::

### 5.2 Lipsitch, Tchetgen Tchetgen, and Cohen (2010)

::: {.case}
Paper: "Negative Controls: A Tool for Detecting Confounding and Bias in Observational Studies," Epidemiology.

Method: systematically distinguishes negative-control exposure from negative-control outcome, using relationships that should be zero in theory to probe confounding, selection, and measurement bias.

Data: the paper uses epidemiological designs to illustrate the choice and interpretation of negative controls.

Result: when a valid negative control shows an association, it can veto some of the unbiasedness assumptions that support the main analysis.

Limitation: a zero association cannot prove unbiasedness, especially when the negative control does not share the confounding structure of the main result or has too little power.
:::

### 5.3 Lee (2009)

::: {.case}
Paper: "Training, Wages, and Sample Selection: Estimating Sharp Bounds on Treatment Effects," The Review of Economic Studies.

Method: when, in a randomized experiment, outcomes are observed only for some people and the treatment affects who is observed, trimming under monotone selection gives sharp bounds on the effect for the always-recorded, together with estimators and their asymptotic distribution.

Data: the Job Corps randomized experiment in job training. Wages exist only for the employed, and the training itself changes employment.

Result: the bounds show that the training raised wages, consistent with the explanation that training raises earnings by building human capital and not only by promoting employment.

Limitation: monotone selection is an assumption; the bounds refer only to those who would be employed whether or not they were trained, not to the average effect over everyone.
:::

### 5.4 Oster (2019)

::: {.case}
Paper: "Unobservable Selection and Coefficient Stability: Theory and Evidence," Journal of Business & Economic Statistics.

Method: under the proportional selection assumption, derives a bias-adjusted treatment effect from the ratio of the coefficient movement to the movement in $R^2$, giving an estimator that depends on $\delta$ and $R^2_{\max}$, and the $\delta$ at which the effect is zero.

Data: an illustration using education and wages, together with highly cited papers in top economics journals that invoke coefficient stability, and a set of randomized-experiment papers used to calibrate $R^2_{\max}$.

Result: judging robustness by coefficient stability alone can badly misjudge it; with results from randomized experiments as the reference, taking $R^2_{\max} = 1.3\,R^2_{\mathrm{long}}$ keeps ninety percent of the randomized results robust, and under this standard about 45% of the results in nonrandomized studies remain robust (see Oster 2019, p. 189).

Limitation: $\delta$ and $R^2_{\max}$ are both judgments that need an argument; the structural condition that the observed and unobserved parts are uncorrelated is hard to test in practice; and the meaning of $\delta$ mixes in how the two sets of factors act on the outcome.
:::

## 6 A Full Walkthrough on the Nova Data

Sections 6.1 to 6.4 use Nova's original data, and so do Sections 6.7 and 6.8. Sections 6.5, 6.6, and 6.9 are each an extended world: each world has its own seed, its data are stored in a file, and the code block reads them in directly; all three worlds are simulations with a constant effect of 0.20, so the truth is known. The code blocks run in order, and later blocks use `nova`, `fit`, and `f3` from Section 6.1. Each section is read the same way: first say which assumption is deliberately broken in this world and how badly, then see whether the tool detects it, and finally compare with the truth to see whether the bounds or test the tool delivers hold up. The advantage of simulation is that the answer is known; the price is that the direction of the failure is also set by the designer; in real research, the direction itself is an assumption that needs an argument.

### 6.1 DGP and the Naive Result

```r
set.seed(1515)
N <- 8000
x <- rnorm(N)
u_management <- rnorm(N)
adopt <- rbinom(N, 1, plogis(-0.2 + 0.7*x + 0.9*u_management))
tau <- 0.20
log_sales <- 2 + tau*adopt + 0.45*x + 0.65*u_management + rnorm(N, sd=0.75)
pre_policy_complaints <- 0.55*u_management + 0.20*x + rnorm(N, sd=0.80)
nova <- data.frame(x, adopt, log_sales, pre_policy_complaints, u_management)
f3 <- function(v) noquote(formatC(v, format = "f", digits = 3))   # print with 3 decimals
fit    <- lm(log_sales ~ adopt + x, nova)
fit_or <- lm(log_sales ~ adopt + x + u_management, nova)            # oracle: uses u
fit_nc <- lm(pre_policy_complaints ~ adopt + x, nova)
f3(sapply(list(naive = fit, oracle = fit_or, negative_control = fit_nc),
          function(f) coef(summary(f))["adopt", 1:2]))
```

| Estimator or diagnostic | Estimate | SE |
|---|---:|---:|
| Naive adjusted adoption | 0.696 | 0.023 |
| Oracle including management | 0.177 | 0.019 |
| Negative-control outcome | 0.413 | 0.022 |

In the log-odds of adoption the coefficient on $u$ is 0.9, and in sales the coefficient on $u$ is $0.65$: merchants with stronger management capability are more likely to adopt and also sell more to begin with, and the naive regression counts this difference as the effect of the assistant. Complaints are determined only by $u$ and $x$ and are unrelated to adoption; they are higher among adopters only because adopters have higher $u$. The oracle puts $u$ back into the regression, the coefficient returns to near the true value, and the gap $0.200 - 0.177 = 0.023$ is within sampling error.

### 6.2 Robustness Contour and a Check against sensemakr

The `sensemakr` package implements Theorems 1 and 2 and the bounds of Section 4.2. The block below first computes $\mathrm{RV}$ with it, then computes it again by hand from Theorem 2 (i); finally, it uses $U$, which only the simulation has, to check Theorem 1.

```r
library(sensemakr)
sm  <- sensemakr(model = fit, treatment = "adopt", benchmark_covariates = "x",
                 kd = 1:3, alpha = 0.05)
st  <- sm$sensitivity_stats
f2  <- st$t_statistic^2 / st$dof                       # f^2 = t^2 / df
rv  <- (sqrt(f2^2 + 4 * f2) - f2) / 2                  # Theorem 2 (i)
pr2 <- function(f, v) { t <- coef(summary(f))[v, "t value"]; t^2 / (t^2 + f$df.residual) }
r2_dz <- pr2(lm(adopt ~ u_management + x, nova), "u_management")   # needs u: simulation only
r2_yz <- pr2(fit_or, "u_management")
bias  <- st$se * sqrt(st$dof) * sqrt(r2_yz * r2_dz / (1 - r2_dz))  # Theorem 1
f3(c(rv_sensemakr = st$rv_q, rv_hand = rv, rv_alpha = st$rv_qa, r2yd_x = st$r2yd.x,
     r2_dz = r2_dz, r2_yz = r2_yz, bias_formula = bias,
     naive_minus_oracle = coef(fit)[["adopt"]] - coef(fit_or)[["adopt"]]))
```

`sensemakr` and the hand calculation from Theorem 2 (i) agree, $\mathrm{RV} = 0.287$; $\mathrm{RV}_\alpha = 0.271$ and $R^2_{Y\sim D\mid X} = 0.103$. For $U$, the two partial $R^2$ are $0.136$ and $0.406$, and the bias given by Theorem 1, $0.519$, matches the naive-minus-oracle difference of $0.519$. In the figure, the horizontal axis measures how much $U$ explains adoption, as a partial $R^2$, the vertical axis how much $U$ explains sales, as a partial $R^2$, and the color gives the adjusted effect. The figure goes only up to $0.30$, and zero appears only in the upper-right corner: within this range, pushing the estimate to zero requires both strengths to be close to $0.287$; the figure in Section 6.3 widens the range and shows the zero contour in full.

![Omitted-variable sensitivity contour. As the unobserved factor predicts both adoption and sales more strongly, the adjusted effect moves from the naive 0.696 toward zero.](assets/fig/fig_25_robustness_contour.svg)

### 6.3 Benchmark Bounds and the Extreme Scenario

```r
bd <- sm$bounds                                        # k = 1, 2, 3 times x (Section 4.2)
f3(cbind(k = 1:3, r2dz = bd$r2dz.x, r2yz = bd$r2yz.dx, est = bd$adjusted_estimate,
         lo = bd$adjusted_lower_CI, hi = bd$adjusted_upper_CI))
f3(f2 / (c(1, 0.75, 0.5) + f2))   # R2_{D~U|X} that brings the estimate to zero, Theorem 2 (iii)
f3(c(r2_d_x = pr2(lm(adopt ~ x, nova), "x"), r2_y_x = pr2(fit, "x")))   # x's own partial R2
```

For $x$, the partial $R^2$ with the treatment is $0.076$ and with the outcome $0.122$. By the formulas of Section 4.2, a confounder 1 times as strong as $x$ corresponds to $(0.082, 0.164)$, not $(0.076, 0.122)$: the treatment-side entry is the result of the conversion to $R^2/(1-R^2)$, and the outcome-side entry also contains the amplification brought by the collider. The adjusted estimates at the three multiples are 0.449 (interval $[0.406, 0.492]$), 0.174 ($[0.134, 0.214]$), and $-0.135$ ($[-0.172, -0.099]$): confounding 1 times as strong as $x$ does not change the sign, at 2 times the estimate has already dropped to near the true value 0.200, and at 3 times it turns negative. The values at 2 and 3 times are numbers from this one sample: that the 2 times estimate lands near 0.200 does not show that 2 times is the right benchmark.

For $x$, the three intervals treat the two partial $R^2$ as known numbers, while both are estimated from the same 8,000 merchants. A bootstrap counts this sampling error: draw 8,000 merchants from the sample with replacement, recompute the regression, the two partial $R^2$, and the adjusted estimates, and repeat 100,000 times. The standard deviation of an adjusted estimate over the draws is its bootstrap standard error: 0.029, 0.043, and 0.066 at 1, 2, and 3 times; the interval above uses 0.020 at 2 times. The 95% percentile interval is the range of the middle 95% of the draws. At 2 times the percentile interval is $[0.09, 0.26]$, about twice as wide as $[0.134, 0.214]$; at 1 times its lower end is 0.39, and at 3 times its upper end is $-0.01$, so at every multiple the interval stays on one side of zero. Which interval to use depends on the question. For a confounder whose two partial $R^2$ are given numbers, such as one point on the contour plot below, use the interval that takes the strength as known; for a confounder described as "$k$ times as strong as $x$," the strength of $x$ is itself an estimate, so use the bootstrap interval.

The simulation knows the answer: the true $U$ is 1.67 times as strong as $x$ on the treatment side and 2.53 times as strong on the outcome side (both computed, as Section 4.2 requires, with the part of $U$ that $x$ does not explain), and the adjusted estimate at these two multiples is 0.177, the oracle estimate itself: here the bound is attained. "As strong as the strongest observed covariate" underestimates the true confounding here. On the contour plot below, the true $U$ lies below and to the left of the zero contour, near the contour of the true value: it is below $\mathrm{RV}$ on the treatment side and above $\mathrm{RV}$ on the outcome side, does not cross the zero contour, and yet is far stronger than the 1 times benchmark. The extreme-scenario row shows that if $U$ explains all, 75%, or 50% of the outcome's residual variance, it needs to explain only $0.103$, $0.133$, and $0.187$ of the treatment's residual variance, respectively, to push the estimate to zero.

![Omitted-variable contours, benchmarks, and the robustness value. Solid lines are contours of the adjusted estimate, the dashed line is zero, and the dotted line is the true value 0.20; triangles are the bounds at 1, 2, and 3 times x, the circle is RV = 0.287 on the diagonal, and the diamond is the true U of the simulation.](assets/fig/fig_25_contour_bench.svg)

![The extreme scenario. When U explains 100%, 75%, and 50% of the outcome's residual variance, the adjusted estimate falls as U's partial R² with the treatment rises, crossing zero at 0.103, 0.133, and 0.187 respectively; tick marks show the positions of 1 to 3 times x and of the true U.](assets/fig/fig_25_extreme.svg)

### 6.4 Identified Set

```r
b <- coef(fit)[["adopt"]]
bias_cap <- seq(0, 0.45, by = 0.01)
region <- data.frame(bias_cap, lower = b - bias_cap, upper = b + bias_cap)
f3(as.matrix(region[c(1, nrow(region)), ]))
```

With the allowed bias at 0.45, the lower bound is 0.246, and the set still lies above both zero and the true value: the actual bias is 0.496, larger than every cap in the figure. How far $B$ may reasonably be relaxed is something the figure itself cannot answer, which is why Section 6.3 compares with observed covariates.

![The identified set as the allowed absolute omitted-variable bias grows. The weaker the assumption, the wider the set; over the range shown (bias allowed up to 0.45) the set contains neither zero nor the true effect of 0.200, because the actual bias, 0.496, exceeds every cap shown.](assets/fig/fig_25_identification_region.svg)

### 6.5 Falsification Tests: A Lagged Outcome and Two Control Groups

The first extended world (seed 233001). There are 8,000 merchants; $x$ is observed, while management capability $u$ and local demand $v$ are both unobserved. Last year's sales, $y^{\mathrm{pre}} = 1.9 + 0.45x + 0.50u + 0.55v + e^{\mathrm{pre}}$, are determined before any offer; this year, $Y(0) = 2 + 0.45x + 0.65u + 0.55v + e$ and $Y(1) = Y(0) + 0.20$. The platform offers the assistant to some merchants, and those offered adopt or decline. The treated group is the adopters, control group I the decliners, and control group II the merchants not offered. In variant A selection on observables holds: everyone has an offer probability of 0.5, and adoption depends only on $x$. In variant B it does not: the platform offers first in regions with weak demand (the offer probability falls with $v$), and adoption also depends on $u$. So at every $x$ the decliners have lower $u$ than the adopters, and using I as the control overstates the effect; the not-offered have higher $v$ than the adopters but also lower $u$, two forces in opposite directions, and the parameters here let the gap in $v$ dominate, so using II as the control understates the effect on net. The signs in A3 are built in by construction here, and for II the sign is a net sign, left after the two biases offset each other. Each estimate below is an OLS regression with a linear term in the observed covariate, which estimates the adjusted comparison used for bracketing when the outcome is linear in that covariate.

```r
F <- readRDS("nova_falsification.rds")
fal <- function(dat, ctrl, y) {                       # adopters vs control group(s), adjusted for x
  s <- dat[dat$group %in% c("adopter", ctrl), ]
  f <- lm(s[[y]] ~ adopt + x, s)
  c(est = coef(f)[["adopt"]], confint(f)["adopt", ])
}
f3(rbind(A_placebo_I = fal(F$a, "decliner", "y_pre"),
         B_placebo_I = fal(F$b, "decliner", "y_pre"),
         B_effect_I  = fal(F$b, "decliner", "log_sales"),
         B_effect_II = fal(F$b, "not_offered", "log_sales"),
         B_pooled    = fal(F$b, c("decliner", "not_offered"), "log_sales"),
         B_did_I     = fal(transform(F$b, dy = log_sales - y_pre), "decliner", "dy"),
         A_effect_I  = fal(F$a, "decliner", "log_sales"),
         A_effect_II = fal(F$a, "not_offered", "log_sales")))
ctrl_diff <- function(dat) {                           # control II minus control I, adjusted for x
  ctl <- dat[dat$group != "adopter", ]
  f <- lm(log_sales ~ I(group == "not_offered") + x, ctl)
  c(est = coef(f)[[2]], confint(f)[2, ])
}
f3(rbind(A = ctrl_diff(F$a), B = ctrl_diff(F$b)))
```

In variant A the placebo is $-0.026$, with interval $[-0.095, 0.042]$, which covers zero; in 2,000 simulated samples of the same design, the share of these intervals that cover zero is 0.9525 (Monte Carlo standard error 0.0048), in line with the nominal 95%. So the "pass" in a single sample is an ordinary pass. In variant B the placebo is 0.357, with interval $[0.292, 0.423]$; all 2,000 samples reject zero. The placebo detects the bias but is smaller than the bias: under Monte Carlo, the estimate with I as the control is too high by 0.502 on average, while the placebo averages only 0.387, and the ratio of the two is about the ratio of last year's to this year's loading on $u$, 0.50 to 0.65 (Section 3.1).

The two control groups give 0.696 (interval $[0.626, 0.765]$; that it equals the naive estimate of Section 1, also 0.696, is a coincidence) and $-0.156$ ($[-0.215, -0.096]$), and the true value 0.20 lies between them; under Monte Carlo the two biases are $+0.502$ and $-0.326$, and all 2,000 samples bracket the truth. The difference between the two control groups after adjusting for $x$ is 0.840, with interval $[0.783, 0.896]$, far from zero: by Theorem 3 (iii), at least one group is not comparable. The bracketing interval $[-0.156, 0.696]$ contains zero; it bounds the effect but does not decide its sign. Pooling the two groups gives 0.131, with a Monte Carlo bias of $-0.055$ and an interval that covers the truth in only 0.568 of the samples: the biases cancel only in part. Differencing this year against last year with I as the control gives 0.338, with a Monte Carlo bias still at 0.115: differencing removes only the part of the $u$ loading that the two years share, and the difference between this year's 0.65 and last year's 0.50 remains in the estimate, which is exactly the form in which the parallel trends of Chapter 21 fail here.

In variant A the two control groups give 0.133 and 0.165, and both intervals cover 0.20; 0.133 is 1.8 standard errors below the truth, which is sampling fluctuation and should not be read as "close." The difference between the two control groups is $-0.021$, with interval $[-0.080, 0.039]$, which covers zero; across 2,000 samples this test rejects zero in a share of 0.0545, in line with the nominal 5% level.

![Placebo and effect estimates in the two variants (95% intervals). The placebo of variant A covers zero; the placebo of variant B is 0.357, and the estimates with the decliners and with the not-offered as controls, 0.696 and −0.156, bracket the true value 0.20 (the shaded band is the interval between the two estimates).](assets/fig/fig_25_falsification.svg)

### 6.6 Lee and Manski Bounds

The second extended world (seed 233011): a random rollout in which 4,000 of 8,000 merchants receive the assistant at random, and next quarter's sales are recorded only for merchants still in business. Both $x$ and $u$ are uniform on $[-\sqrt{3}, \sqrt{3}]$ and the noise $e$ is uniform on $[-1.3, 1.3]$, so the outcome is bounded; $Y(0) = 2 + 0.45x + 0.65u + e$, $Y(1) = Y(0) + 0.20$. A merchant's propensity to close is a latent variable, and the merchant is still in business when the propensity does not exceed a threshold; the threshold is higher for the treated group, so $R_i(1) \geq R_i(0)$ holds for every merchant and monotone selection is built in by construction. The extra stores the assistant keeps open are ones with weaker management capability, so the complete-case comparison is biased downward.

```r
L <- readRDS("nova_attrition.rds"); d <- L$data
q  <- tapply(d$retained, d$treat, mean)                # q_0, q_1
p  <- (q[["1"]] - q[["0"]]) / q[["1"]]                 # pi_trim
y1 <- sort(d$log_sales[d$treat == 1 & d$retained == 1])
m0 <- mean(d$log_sales[d$treat == 0 & d$retained == 1])
low_mean <- function(v, p) {                           # mean of the lowest share 1 - p of sorted v
  m <- (1 - p) * length(v); k <- floor(m)
  (sum(v[seq_len(k)]) + (m - k) * v[k + 1]) / m
}
lee <- c(lo = low_mean(y1, p) - m0, hi = -low_mean(-rev(y1), p) - m0)   # Theorem 5 (ii)
arm <- function(k) {                                   # Theorem 5 (i): bounds on E[Y(k)]
  s <- d$retained[d$treat == k]
  sum(d$log_sales[d$treat == k & d$retained == 1]) / length(s) + L$support * (1 - mean(s))
}
cc <- coef(lm(log_sales ~ treat, d[d$retained == 1, ]))[["treat"]]   # complete-case
f3(c(q, pi_trim = p, complete_case = cc, lee, arm1 = arm(1), arm0 = arm(0),
     manski_lo = arm(1)[[1]] - arm(0)[[2]], manski_hi = arm(1)[[2]] - arm(0)[[1]]))
```

The recording rates are $q_1 = 0.866$ and $q_0 = 0.697$, and the share to be trimmed from the treated group is $\pi_{\mathrm{trim}} = 0.196$. The complete-case comparison is 0.069, with interval $[0.016, 0.122]$, which misses the truth; across 1,000 simulated samples its interval never once covers 0.20. The Lee bounds are $[-0.295, 0.442]$, 0.737 wide. The Manski bounds, group by group: the known range of the outcome is $[-1.205, 5.405]$, $\mathbb{E}[Y(1)] \in [1.842, 2.726]$, and $\mathbb{E}[Y(0)] \in [1.197, 3.203]$; the control group has more missing outcomes, and its bounds are much wider; subtracting gives bounds on the effect of $[-1.361, 1.529]$, 2.890 wide. The width of the Lee bounds is about a quarter of that of the Manski bounds (ratio 0.255), which is what monotonicity buys. Both sets cover the truth in all 1,000 samples; in this sample both also contain zero, so they do not decide the sign. The average Lee bounds over the 1,000 samples are $[-0.313, 0.439]$, which approximates the population identified set; the difference between a single sample's bounds and this average is sampling error, and that is exactly what the inference of Section 4.5 deals with. The target of the Lee bounds is the always-recorded merchants, those that stay in business in either arm, and here it equals the average effect only because every store in the simulation has the same effect. Inference on the end points is in Section 4.5.

![Complete-case comparison, Lee bounds, and Manski bounds. The complete-case comparison, 0.069, misses the true value 0.20; the Lee bounds [−0.295, 0.442] (the thin line is the 95% interval of Section 4.5) and the Manski bounds [−1.361, 1.529] both contain the true value, and both also contain zero.](assets/fig/fig_25_attrition_bounds.svg)

### 6.7 Rosenbaum Bounds

Back to Nova's original data: match adopters to non-adopters one-to-one on $x$ (greedy nearest neighbor, without replacement, with a caliper of one tenth of the standard deviation of $x$), apply the sign test to each pair's difference in sales, and then relax $\Gamma$ by Theorem 4.

```r
pair_match <- function(x, d, caliper) {                # greedy 1:1 on x, without replacement
  tr <- which(d == 1); tr <- tr[order(-x[tr], tr)]; co <- which(d == 0); free <- rep(TRUE, length(co))
  out <- NULL
  for (i in tr) {
    dist <- abs(x[co] - x[i]); dist[!free] <- Inf; j <- which.min(dist)
    if (dist[j] <= caliper) { out <- rbind(out, c(i, co[j])); free[j] <- FALSE }
  }
  out
}
pp <- pair_match(nova$x, nova$adopt, 0.1 * sd(nova$x))
dd <- nova$log_sales[pp[, 1]] - nova$log_sales[pp[, 2]]
p_upper <- function(diffs, G) {                        # Theorem 4: bound on the sign-test p-value
  dd <- diffs[diffs != 0]
  pbinom(sum(dd > 0) - 1, length(dd), G / (1 + G), lower.tail = FALSE)
}
G_bd <- function(diffs) exp(uniroot(function(lg) p_upper(diffs, exp(lg)) - 0.05, c(0, 3), tol = 1e-10)$root)
c(adopters = sum(nova$adopt), pairs = nrow(pp), mean_diff = round(mean(dd), 3),
  se = round(sd(dd) / sqrt(length(dd)), 3), share_pos = round(mean(dd > 0), 3),
  Gamma_bd_0 = round(G_bd(dd), 2), Gamma_bd_020 = round(G_bd(dd - 0.20), 2))
```

Of the 3,670 adopters, 3,211 find a control within the caliper; the remaining 459 lie in the upper part of the distribution of $x$, where adopters outnumber non-adopters; for almost all of the unmatched adopters, the non-adopters within the caliper have already been matched to other adopters, so the matched result describes only the matched adopters. The mean within-pair difference in sales is 0.703 (standard error 0.024), even higher than the naive regression's 0.696: matching balances only $x$, and the imbalance in $u$ is left untouched. Rosenbaum bounds do not correct this number; they only answer how much hidden bias it would take to invalidate the test. In 69.4% of the pairs the adopter sells more. At $\Gamma = 1$ the sign-test p-value is negligibly small. For testing "no effect," $\Gamma_{\mathrm{bd}} = 2.13$: if hidden bias can make the adoption odds of one merchant in a pair 2.13 times those of the other, the conclusion at the 5% level no longer holds; for testing "the effect is 0.20," $\Gamma_{\mathrm{bd}} = 1.67$: after 0.20 is subtracted from each pair's difference, the share of positive signs falls to 0.639, closer to one half, and a smaller $\Gamma$ suffices to make it insignificant.

The simulation knows $u$: the adoption odds ratio within each pair that $u$ causes has a median of 2.61, and 60.7% of the pairs exceed 2.13. On the scale of $\Gamma$, the hidden bias actually present in Nova exceeds $\Gamma_{\mathrm{bd}}$: if $\Gamma$ is set as large as the odds ratio that $u$ actually causes in most pairs, this test cannot rule out "no effect." This is the verdict of a bound, not a fact: if the effect were zero, the actual $u$ would push the share of positive signs only to 0.639 (the share above, after subtracting 0.20), not to the observed 0.694, because $\Gamma$ takes the worst case on the outcome side. For comparison, a logit estimated without $u$ gives a factor of 1.82 on the adoption odds for each standard deviation of $x$. These are all comparisons; $u$ is normally distributed, and no finite $\Gamma$ holds for every pair.

![Rosenbaum bounds. The curve is Γ/(1+Γ); the dashed lines are the observed shares of pairs in which the adopter is higher, 0.694 when testing no effect and 0.639 when testing an effect of 0.20; the two vertical lines are the corresponding Γ_bd values, 2.13 and 1.67, and a tick marks the median within-pair odds ratio of the simulation, 2.61.](assets/fig/fig_25_rosenbaum_gamma.svg)

### 6.8 Oster's $\delta$

```r
s0 <- summary(lm(log_sales ~ adopt, nova)); s1 <- summary(fit)
b0 <- coef(s0)["adopt", 1]; r0 <- s0$r.squared; b1 <- coef(s1)["adopt", 1]; r1 <- s1$r.squared
vy <- var(nova$log_sales); vx <- var(nova$adopt); tx <- var(resid(lm(adopt ~ x, nova)))
rmax <- c(r13 = 1.3 * r1, oracle = summary(fit_or)$r.squared, one = 1)   # oracle needs u
d_approx <- b1 * (r1 - r0) / ((b0 - b1) * (rmax - r1))          # Theorem 6 (ii), beta = 0
b_delta1 <- b1 - (b0 - b1) * (rmax - r1) / (r1 - r0)            # approximation at delta = 1
d_exact <- function(rm, beta = 0) {                              # Theorem 6 (i): Proposition 3
  nu <- b1 - beta; db <- b0 - b1; c3 <- nu^3 * (tx * vx - tx^2)
  (nu * (r1 - r0) * vy * tx + nu * vx * tx * db^2 + 2 * nu^2 * tx * db * vx + c3) /
    ((rm - r1) * vy * db * vx + nu * (rm - r1) * vy * (vx - tx) + nu^2 * tx * db * vx + c3)
}
f3(c(b0 = b0, r0 = r0, b1 = b1, r1 = r1))
f3(rbind(rmax, delta_bd_approx = d_approx, delta_bd_exact = d_exact(rmax), beta_at_delta1 = b_delta1))
```

The short regression gives 0.906 ($R^2$ 0.156), and the long regression 0.696 ($R^2$ 0.259). The results for three values of $R^2_{\max}$:

| $R^2_{\max}$ | $\delta_{\mathrm{bd}}$, approximation | $\delta_{\mathrm{bd}}$, Proposition 3 | Approximate adjusted estimate at $\delta = 1$ |
|---|---:|---:|---:|
| $1.3\,R^2_{\mathrm{long}} = 0.337$ | 4.38 | 2.61 | 0.537 |
| Regression including $u$, 0.560 | 1.134 | 1.104 | 0.082 |
| 1 | 0.460 | 0.516 | $-0.816$ |

In the simulation, the true $\delta$ is 0.890 in the DGP and 0.883 in this sample. Under the 1.3 rule, both the approximation and Proposition 3 say that $\delta_{\mathrm{bd}}$ is far above 1, and the conclusion looks robust; yet the adjusted estimate at $\delta = 1$, 0.537, is far from the true 0.20, because 0.337 is far below this world's true $R^2_{\max}$. With the true 0.560, $\delta_{\mathrm{bd}}$ is about 1.1, the true $\delta$ is below it, and the sign does hold up. With the third value, 1, $\delta_{\mathrm{bd}}$ drops to about 0.5, and the conclusion looks "not robust" again. If one insists on $\delta = 1$, the approximation flips the conclusion as soon as $R^2_{\max}$ exceeds 0.600, and the true $R^2_{\max}$ of this world, 0.560, is not far from the flip point. The same data, three values of $R^2_{\max}$, three verdicts; under the 1.3 rule the approximation gives 4.38 and Proposition 3 gives 2.61, so any citation must say which one is used. Nova has only one control, so the $\delta = 1$ column coincides with the unrestricted solution, and the whole difference between the two values of $\delta_{\mathrm{bd}}$ comes from the approximation's linear extrapolation in $\delta$. By Theorem 6 (iii), $R^2_{\max} = 0.560$ corresponds to an outcome-side partial $R^2$ of $(0.560 - 0.259)/(1 - 0.259)$, exactly the 0.406 of the true $U$ in Section 6.2.

### 6.9 The IV Exclusion Restriction

The third extended world (seed 233021): 4,000 of 8,000 merchants are chosen at random to receive a call $Z$ from an account manager who recommends the assistant; the call also comes with general sales advice, worth 0.06 in log sales to every merchant who receives it, whether or not the merchant adopts. So $\beta_Z = 0.06$, and the exclusion restriction fails.

```r
V <- readRDS("res_oster_conley.rds")$iv$data
tsls <- function(y) {                                  # 2SLS of y on adopt, instrument called, control x
  W <- cbind(1, V$adopt, V$x); Z <- cbind(1, V$called, V$x)
  A <- solve(crossprod(Z, W)); b <- A %*% crossprod(Z, y)
  s2 <- sum((y - W %*% b)^2) / (nrow(W) - 3)
  se <- sqrt(s2 * (A %*% crossprod(Z) %*% t(A))[2, 2])
  c(est = b[2], lo = b[2] - qnorm(0.975) * se, hi = b[2] + qnorm(0.975) * se)
}
uci <- function(g_lo, g_hi) {                          # Theorem 7 (iii): union from the two end points
  e <- rbind(tsls(V$log_sales - g_lo * V$called), tsls(V$log_sales - g_hi * V$called))
  c(lo = min(e[, "lo"]), hi = max(e[, "hi"]))
}
g_bd <- uniroot(function(g) uci(0, g)[["lo"]], c(0, 0.2), tol = 1e-10)$root
f3(rbind(tsls_b0 = tsls(V$log_sales), uci_0_010 = c(NA, uci(0, 0.10)),
         uci_0_003 = c(NA, uci(0, 0.03)), uci_m010_010 = c(NA, uci(-0.10, 0.10))))
fs <- coef(summary(lm(adopt ~ called + x, V)))["called", ]
f3(c(first_stage = fs[["Estimate"]], F = fs[["t value"]]^2, beta_Z_bd = g_bd,
     itt = coef(lm(log_sales ~ called + x, V))[["called"]], ols = coef(lm(log_sales ~ adopt + x, V))[["adopt"]]))
```

The first-stage coefficient is 0.302 (F statistic 883), so the instrument is strong. In this world OLS is 0.648 and likewise carries selection bias; the instrument solves the selection problem but brings in the problem of a direct effect. 2SLS gives 0.359, with interval $[0.218, 0.500]$, missing the true 0.20. It is exactly the ITT of 0.108 divided by the first stage of 0.302; by Theorem 7 (i), it estimates 0.20 plus $\beta_Z$ divided by the first stage. Across 1,000 simulated samples, the 2SLS interval covers the truth in only 0.227 of them. Allowing $\beta_Z \in [0, 0.10]$ (the call can only help, and by a limited amount), the union is $[-0.118, 0.500]$, which covers the truth in all 1,000 samples, at the price of an interval that already includes zero; with an overly optimistic range, $[0, 0.03]$, the union $[0.118, 0.500]$ covers the truth in 0.721 of the samples; the symmetric $[-0.10, 0.10]$ gives $[-0.118, 0.830]$. As soon as the allowed upper limit of the direct effect reaches 0.065, zero enters the union: this is the breakdown value of the exclusion restriction. That the breakdown value is close to the true 0.06 is only a coincidence: the breakdown value is approximately the first-stage coefficient times the lower end of the 2SLS interval, and it does not estimate $\beta_Z$.

![The union of IV intervals as the allowed upper limit g of the direct effect varies (range [0, g]). The shaded area is the union; the dashed line is the 2SLS estimate for Y − gZ; zero enters the union when g reaches 0.065, and the true direct effect is 0.06.](assets/fig/fig_25_conley_uci.svg)

### 6.10 The Full Reconciliation

The table below arranges Nova's results according to the minimal reporting table of Section 4.7.

| Reporting item | Nova |
|---|---|
| Naive estimate (SE) | 0.696 (0.023) |
| $R^2_{Y\sim D\mid X}$ | 0.103 |
| $\mathrm{RV}$, $\mathrm{RV}_\alpha$ | 0.287, 0.271 |
| Adjusted estimates at 1, 2, and 3 times $x$ | 0.449, 0.174, $-0.135$ |
| Bootstrap intervals at 1, 2, and 3 times $x$ | $[0.39, 0.50]$, $[0.09, 0.26]$, $[-0.27, -0.01]$ |
| Negative-control outcome (SE) | 0.413 (0.022) |
| $\Gamma_{\mathrm{bd}}$ (no effect) | 2.13 |
| $\delta_{\mathrm{bd}}$ ($R^2_{\max} = 1.3\,R^2_{\mathrm{long}}$; approximation, Proposition 3) | 4.38, 2.61 |
| Simulation only: oracle, truth | 0.177, 0.200 |

The bootstrap intervals are the 95% percentile intervals of Section 6.3, which count the sampling error in the strength of $x$.

The large sample estimates the naive association of $0.696$ very precisely, yet it lies far from the true effect of $0.200$. The oracle coefficient of $0.177$ shows that the bias is indeed produced by latent management. The negative control's $0.413$ shows that the same selection process has already contaminated the pre-treatment outcome. Every entry of the reporting table says the same thing: the zero contour lies between the 2 times and 3 times benchmarks, $\Gamma_{\mathrm{bd}}$ is only slightly above the odds ratio of 1.82 that corresponds to one standard deviation of $x$, the 1 times benchmark preserves the sign, and the 2 times benchmark already reaches the neighborhood of the true value. Looking only at the 1 times benchmark and at $\delta_{\mathrm{bd}}$ under the 1.3 rule, a researcher would declare the conclusion robust; in the simulation the true confounding is much stronger than the strongest observed covariate. Sensitivity analysis will not conjure the oracle back out of thin air, but it tells the reader clearly what confounding strength it would take to push the result to zero, and which effect values can still be ruled out under a credible $B$ (Section 3.9). Whether confounding that strong exists still has to be settled by going back to the adoption mechanism itself.

## 7 Failure Modes and Robustness

First, mistaking coefficient stability for causal robustness. Stability after adding more observed controls only shows that those controls did not change the linear projection; it places no restriction on unobserved factors, and the movement of a coefficient must be read against the movement of $R^2$ (Section 3.6).

Second, treating the robustness value as a quality score, or reading it as the strength of a single variable. A value of $0.287$ is neither large nor small in itself (Section 2.3); it is a lower bound on the larger of the two partial $R^2$, and a confounder that is weaker than it on one side and very strong on the other can still overturn the conclusion. It answers "how strong," not "how likely."

Third, treating a benchmark as an upper bound. "As strong as the strongest observed covariate" is a comparison, not evidence that the unobserved factor is weaker; Nova's true confounding is 1.7 to 2.5 times as strong as its only observed covariate. The informal benchmarking practice also understates a confounder of the same strength (Section 4.2).

Fourth, picking negative controls that do not share the bias structure (Section 3.1), or treating a passed placebo as proof of the assumption. Continuing to treat the main estimate as unbiased after a placebo turns significant, mentioning it only in a footnote, is inconsistent evidentiary logic; when a placebo is significant, its size is not the size of the bias either.

Fifth, treating bracketing with two control groups as a conclusion that comes for free. Bracketing requires the two groups' biases to have opposite signs, which is an assumption about unobserved factors that the data cannot test; the two groups may be biased toward the same side, and pooling them does not make the bias disappear (Section 3.3).

Sixth, treating Lee bounds as bounds on the average effect, or forgetting the monotonicity they rest on. Lee bounds refer only to the always-recorded; when the treatment makes some people stay and others leave, trimming loses its basis (Section 3.5).

Seventh, reading $\Gamma$ as a bound on the effect size, or speaking of "the true $\Gamma$." The parameter $\Gamma$ constrains only the ratio of the treatment odds within a pair (Section 3.4).

Eighth, reporting only Oster's $\delta_{\mathrm{bd}}$ without $R^2_{\max}$ and the algorithm. On the same Nova data, the choice of $R^2_{\max}$ yields opposite verdicts, and the approximation and Proposition 3 can also differ a great deal (Section 6.8).

Ninth, confusing the identified set with the confidence interval. The former expresses assumption uncertainty, the latter sampling uncertainty, and both need to be reported; the union of IV intervals belongs to the latter (Section 4.5).

Tenth, doing only single-axis sensitivity. In reality several assumptions loosen at once, and the breakdown frontier is more honest than one-at-a-time checks.

Eleventh, treating the sensitivity analysis itself as something to pick from. Trying several values of $R^2_{\max}$, several benchmarks, and several sets $\mathcal{B}_Z$ and reporting only the best-looking one is no different from specification searching. Parameters, benchmarks, and ranges should be fixed before the results are seen; the principle of Chapter 18 that design comes before analysis applies to sensitivity analysis as well.

Finally, sensitivity analysis cannot substitute for a better design. If you can obtain a random rollout, a valid IV, or a more credible cutoff, improve the assignment mechanism first; sensitivity analysis quantifies the remaining fragility; it does not provide decoration for a weak design.

The minimal reporting table that should accompany a regression under selection on observables is listed among the reporting standards in Section 5.8 of Chapter 37.

## 8 Further Reading

::: {.readings}
Required reading:

- Cinelli and Hazlett (2020). Linear OVB, partial $R^2$, the robustness value, and bounds benchmarked on observed covariates; Sections 2.2, 2.3, and 4.2 of this chapter.
- Lipsitch, Tchetgen Tchetgen, and Cohen (2010). The basic logic of the negative-control design.
- Rosenbaum (1987). Testing and bracketing with a second control group; Section 3.3 of this chapter.
- Lee (2009). Trimming bounds under monotone sample selection.

Further reading:

- Rosenbaum (2002). Hidden-bias bounds for matched observational studies.
- Manski (1990). Bounds on treatment effects without additional assumptions.
- Oster (2019). Coefficient stability, proportional selection, and $\delta$; Altonji, Elder and Taber (2005) is its precursor.
- Conley, Hansen and Rossi (2012). Inference with instruments that satisfy the exclusion restriction only approximately.
- Imbens and Manski (2004). Confidence intervals for partially identified parameters.
- Rambachan and Roth (2023). Parallel-trends sensitivity and honest confidence sets.
- Masten and Poirier (2020). Breakdown frontiers and the joint loosening of multiple assumptions.
- Eggers, Tuñón and Dafoe (2024). The classification and use of placebo tests.
- VanderWeele and Ding (2017). The E-value, which does not rely on a linear model.
:::

::: {.apa-refs}
- Altonji, J. G., Elder, T. E., & Taber, C. R. (2005). Selection on observed and unobserved variables: Assessing the effectiveness of Catholic schools. *Journal of Political Economy, 113*(1), 151-184. https://doi.org/10.1086/426036
- Cinelli, C., & Hazlett, C. (2020). Making sense of sensitivity: Extending omitted variable bias. *Journal of the Royal Statistical Society: Series B, 82*(1), 39-67. https://doi.org/10.1111/rssb.12348
- Conley, T. G., Hansen, C. B., & Rossi, P. E. (2012). Plausibly exogenous. *The Review of Economics and Statistics, 94*(1), 260-272. https://doi.org/10.1162/rest_a_00139
- Eggers, A. C., Tuñón, G., & Dafoe, A. (2024). Placebo tests for causal inference. *American Journal of Political Science, 68*(3), 1106-1121. https://doi.org/10.1111/ajps.12818
- Imbens, G. W., & Manski, C. F. (2004). Confidence intervals for partially identified parameters. *Econometrica, 72*(6), 1845-1857. https://doi.org/10.1111/j.1468-0262.2004.00555.x
- Lee, D. S. (2009). Training, wages, and sample selection: Estimating sharp bounds on treatment effects. *The Review of Economic Studies, 76*(3), 1071-1102. https://doi.org/10.1111/j.1467-937X.2009.00536.x
- Lipsitch, M., Tchetgen Tchetgen, E., & Cohen, T. (2010). Negative controls: A tool for detecting confounding and bias in observational studies. *Epidemiology, 21*(3), 383-388. https://doi.org/10.1097/EDE.0b013e3181d61eeb
- Manski, C. F. (1990). Nonparametric bounds on treatment effects. *American Economic Review, 80*(2), 319-323 (Papers and Proceedings).
- Masten, M. A., & Poirier, A. (2020). Inference on breakdown frontiers. *Quantitative Economics, 11*(1), 41-111. https://doi.org/10.3982/QE1288
- Oster, E. (2019). Unobservable selection and coefficient stability: Theory and evidence. *Journal of Business & Economic Statistics, 37*(2), 187-204. https://doi.org/10.1080/07350015.2016.1227711
- Rambachan, A., & Roth, J. (2023). A more credible approach to parallel trends. *The Review of Economic Studies, 90*(5), 2555-2591. https://doi.org/10.1093/restud/rdad018
- Rosenbaum, P. R. (1987). The role of a second control group in an observational study. *Statistical Science, 2*(3), 292-306. https://doi.org/10.1214/ss/1177013232
- Rosenbaum, P. R. (2002). *Observational studies* (2nd ed.). Springer.
- VanderWeele, T. J., & Ding, P. (2017). Sensitivity analysis in observational research: Introducing the E-value. *Annals of Internal Medicine, 167*(4), 268-274. https://doi.org/10.7326/M16-2607
:::
