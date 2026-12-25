---
title: "Measurement, Digital Traces & Algorithm-Generated Data"
subtitle: "From Platform Logs and Machine Labels to Valid Inference"
seriesline: "Foundations of Information Systems Economics · Chapter 19"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 19 · Measurement, Digital Traces & Algorithm-Generated Data"
---

## Introduction

Lyra wants to know whether its customer-service AI raises customer satisfaction. Human review is too expensive, so the platform lets an LLM score twenty thousand conversations and draws only a random sample of 1,200 for human re-checking. The labeler looks rather good: the predicted scores are highly correlated with the human scores. The regression also comes out unusually "precise," with an estimated AI effect of $0.72$. Unfortunately, the effect obtained from the true human scores is only about $0.42$.

The problem is not the small sample; it is that the ruler changed. The AI makes the agents phrase things more completely, and the LLM then reads that writing style as extra satisfaction, so it is systematically more lenient toward the treatment group. Twenty thousand measurements do not dilute the bias; they just apply the same crooked ruler twenty thousand times. What the platform calls "naturally occurring data" is not natural either: whether an impression enters the log depends on whether the page loaded, whether the user allowed tracking, and whether the event pipeline dropped packets, and a column of labels may be the joint product of people, models, and a review regime.

This chapter follows the chain by which data are formed and asks about four things: the concept the researcher cares about, what actually happened, what the system recorded, and what a person or model encoded the record into. If construct, event, log, and label are treated as synonyms, big data will only estimate the wrong object more precisely. Lyra's case will show how a random audit reveals this kind of differential measurement error, and how prediction-powered inference (PPI) lets a large volume of cheap predictions contribute precision while a small number of reliable labels do the debiasing. The point is not to trust that the model is unbiased, but to know where it errs and to account for that error in the inference.

## 1 An LLM Label with Decent Accuracy and a Badly Wrong Regression

Lyra turns the AI copilot on or off for its agents conversation by conversation, at random conditional on baseline complexity. If we could obtain a human satisfaction score for every conversation, regressing true satisfaction on treatment and baseline complexity would give a treatment coefficient of $0.419$ with an SE of $0.012$. This is close to the $0.400$ set in the DGP.

Human review is expensive, so the platform uses an LLM to generate a satisfaction score for every conversation. The scatter of model predictions against gold scores lines up roughly along the 45-degree line, which makes it look like a decent labeler. But if we put the LLM score directly on the left-hand side of the regression, the treatment coefficient becomes $0.724$, almost three-quarters larger.

The error comes from asymmetry across groups. The LLM's average label error is $0.038$ on control conversations and $0.251$ on treatment conversations. The model misreads the more complete phrasing that AI assistance brings as extra satisfaction, so the outcome measurement itself is affected by treatment. An ordinary test-set RMSE mixes the two groups together and need not expose this difference, which is fatal for the causal contrast.

::: {.warning}
High predictive accuracy does not guarantee valid downstream inference. Causal research cares about whether the error is correlated with treatment, covariates, and the score of the target parameter, not just about average prediction loss.
:::

## 2 A Four-Layer Measurement Model and the Estimand

### 2.1 Construct, Event, Log, and Label

Platform data pass through four steps between the concept in the researcher's mind and the final column of numbers, and treating them as synonyms is precisely where big data starts to estimate the wrong object precisely. At the top is the construct, the theoretical concept the research truly cares about, such as "customer satisfaction," which has no natural observable counterpart. One layer down are events, the things that actually happened in reality: a conversation, an escalated complaint, a refund. Below that are logs, the traces the system actually kept, the transcript and the event timestamps, because something happening does not mean it was recorded. At the very bottom are labels, the codes a person or model assigns to the log, a human rating scale or an LLM score. Every step between the four layers can go astray, and treating them as one thing is to assume by default that none of these distortions exist.

Each of these four layers corresponds to a question that must be asked separately. Construct validity asks whether the label at the bottom truly represents the theoretical concept at the top: a model that measures "polite tone" very accurately need not be measuring satisfaction. Logging completeness asks whether the step from events to logs treats all events alike, or whether some class of event is systematically dropped. Label validity asks how large the coding error is in the step from logs to labels, in which direction it leans, and whether it is correlated with treatment. Statistical correction can only reach the part of the error in the bottom two layers that the model writes out explicitly: it can correct a ruler that is off, but it cannot make a construct that is measuring the wrong object correct, and the latter is a design problem, not something a correction formula can fix.

Outcome metrics that the platform defines for itself must pass the same test of construct validity. The repeat-purchase rate and the rate at which the same buyer and the same seller transact again (the rematch rate) are often used as proxies for satisfaction or match quality, but the platform's logs record only on-platform transactions. Once a buyer and a seller trust each other, they may move their transactions off the platform to save the commission, so the better the relationship, the fewer repeat transactions may appear on the platform (for further reading, see Gu and Zhu 2021). A feature that raises trust (for example, a more reliable review system) may lower the on-platform repeat-purchase rate; what falls is the number of recorded transactions, not match quality. The construct that the repeat-purchase rate measures is therefore "the relationship that stays on the platform," not "the value of the relationship." The researcher must either restrict the estimand explicitly to on-platform transactions or look for traces of off-platform transactions (for example, the number of times contact details are exchanged in messages) and check whether the treatment also changed the share of transactions completed off the platform.

### 2.2 Machine Labels as Outcome

The laziest use of a machine label is to put it on the left-hand side of the regression as the outcome, but whether it qualifies as a stand-in for the true outcome depends on where it errs, not on how much. Think of a machine label as one cheap measurement equal to the truth plus a reading error; let the true outcome be $Y_i$ and the machine label be

$$\widetilde Y_i = Y_i + e_i.$$

The size of the error $e_i$ is actually secondary; what matters is whether it is the same in the two groups. A ruler that reads high everywhere by the same amount poses no threat to the causal contrast, because the treatment and control groups are raised together and the offset cancels exactly when the two are differenced; what is truly fatal is a ruler that is off by more for one group than for the other. To make that concrete: if the target regression is $Y_i = \alpha + \tau D_i + X_i'\beta + \varepsilon_i$, the bias in the treatment coefficient from using $\widetilde Y$ in place of $Y$ depends on the across-group gap in the error,

$$\mathbb{E}[e_i\mid D_i=1,X_i]-\mathbb{E}[e_i\mid D_i=0,X_i].$$

When the conditional mean of the error is linear and additive in $D_i$ and $X_i$, this gap does not vary with $X_i$ and the bias equals it exactly, as in Lyra's DGP; otherwise the bias generally no longer equals a single gap and depends on how the regression weights the different values of $X_i$. If this gap is zero, that is, if the error is classical mean-zero noise unrelated to treatment, it usually only raises the variance without changing the conditional-mean coefficient, and the regression still hits the right target. Lyra's error is different: the average error is $0.038$ in control and $0.251$ in treatment, so the gap between the groups is large and positive. This is nonclassical outcome error, which does not merely add noise to the estimate but directly shifts the empirical counterpart of the estimand. What actually drives the coefficient is the conditional gap after controlling for $X$. In Lyra, trickier conversations are more likely to use the AI, so treatment is correlated with baseline complexity; after controlling for it, the differential error in the treatment group is about $0.30$. This is how the $0.419$ of Section 1 is inflated to $0.724$ (a difference of exactly $0.305$), and this conditional gap is somewhat larger than the raw group difference of roughly $0.21$ between $0.038$ and $0.251$. This also shows, in passing, which number to watch: $0.038$ and $0.251$ each look like small, harmless measurement errors, and their average looks even more benign, but what is truly fatal is the differential error that stretches with treatment, and it is invisible in any overall metric that pools the two groups.

### 2.3 Machine Variables as Regressor

If a machine prediction is used not as the outcome but as a regressor on the right-hand side, the trouble takes on a different face. The most well-behaved case is classical errors-in-variables, where the error is independent of the truth and mean-zero, and it systematically pushes the slope toward zero, which is called attenuation. The intuition is simple: mixing independent noise into a regressor only raises its variance without touching its covariance with the outcome, and since the slope is roughly the covariance divided by the variance, the denominator is inflated and the slope is diluted. The trouble is that this clean conclusion of bias toward zero holds only when the error is classical; once the error is correlated with the truth, the outcome, or the treatment, the directionality of attenuation is gone, and the bias can be positive or negative and hard to size. Chapter 36 will continue this discussion of generated regressors from the angle of text-as-data and AI research; this chapter first establishes the general logic of measurement and validation. As a common IS example, using a sentiment score that an LLM extracts from reviews as an explanatory variable to predict sales makes that sentiment score a generated regressor: if its error is merely random noise, the slope of sales on sentiment will be systematically depressed, but once that score is consistently biased high for some class of product, attenuation is replaced by a bias of uncertain direction.

Attenuation under classical error has a ready remedy: if the same construct has a second measure from an independent source, the second measure can serve as an instrument for the first. Write the true value of the regressor as $A_i$ (a firm's true IT or AI investment, or a conversation's true satisfaction) and the outcome equation as $Y_i = \alpha + \beta_A A_i + \varepsilon_i$, where $\beta_A$ is the target slope and $\mathrm{Cov}(A_i, \varepsilon_i) = 0$. The researcher does not see $A_i$, only two noisy measures

$$M_{1i} = A_i + e_{1i}, \qquad M_{2i} = A_i + e_{2i},$$

where $M_{1i}$ is the measure that enters the regression (for example, a score coded by an LLM), $M_{2i}$ is a measure from another source (for example, a score coded by humans), and $e_{1i}$ and $e_{2i}$ are the two measures' respective errors. Write $\sigma_A^2 = \mathrm{Var}(A_i)$ and $\sigma_k^2 = \mathrm{Var}(e_{ki})$ for $k = 1, 2$.

::: {.assumption}
**A1 (classical errors in both measures)** (i) $A_i$, $\varepsilon_i$, $e_{1i}$, and $e_{2i}$ have finite variances, $\mathrm{Cov}(A_i, \varepsilon_i) = 0$, and both errors have mean zero; (ii) $e_{1i}$ and $e_{2i}$ are each independent of $(A_i, \varepsilon_i)$, and $e_{1i}$ and $e_{2i}$ are independent of each other; (iii) $\sigma_A^2 > 0$, so that $\mathrm{Cov}(M_{1i}, M_{2i}) = \sigma_A^2 \neq 0$, that is, the two measures are correlated through the construct. The vector $(Y_i, M_{1i}, M_{2i})$ is independent and identically distributed across units.
:::

::: {.theorem}
**Theorem 1 (the second measure as an instrument)** Suppose A1 holds. Let $\hat\beta_A^{\mathrm{OLS}}$ be the OLS slope of $Y_i$ on $M_{1i}$, let $\hat\beta_A^{\mathrm{IV}} = \widehat{\mathrm{Cov}}(Y_i, M_{2i}) / \widehat{\mathrm{Cov}}(M_{1i}, M_{2i})$ be the slope that uses $M_{2i}$ as an instrument for $M_{1i}$, and let $\hat\pi$ be the first-stage slope of $M_{1i}$ on $M_{2i}$. As the sample size goes to infinity,

$$\begin{aligned}
\hat\beta_A^{\mathrm{OLS}} &\xrightarrow{p} \varrho_1 \beta_A, & \qquad \hat\beta_A^{\mathrm{IV}} &\xrightarrow{p} \beta_A, \\
\hat\pi &\xrightarrow{p} \varrho_2, & \qquad \varrho_k &= \frac{\sigma_A^2}{\sigma_A^2 + \sigma_k^2},
\end{aligned}$$

where $\varrho_k$ is the reliability ratio of $M_{ki}$, not a correlation coefficient; $\varrho_1$ is the attenuation factor. If $\beta_A \neq 0$, the ratio of the two slopes satisfies $\hat\beta_A^{\mathrm{OLS}} / \hat\beta_A^{\mathrm{IV}} \xrightarrow{p} \varrho_1$.
:::

The proof sketch: by A1, $A_i$ and $\varepsilon_i$ are uncorrelated, and both errors are unrelated to $A_i$ and $\varepsilon_i$, so $\mathrm{Cov}(M_{1i}, Y_i) = \mathrm{Cov}(M_{2i}, Y_i) = \beta_A \sigma_A^2$ and $\mathrm{Var}(M_{ki}) = \sigma_A^2 + \sigma_k^2$; the two errors are unrelated to each other, so $\mathrm{Cov}(M_{1i}, M_{2i}) = \sigma_A^2$. By the law of large numbers the sample moments converge to these population moments. All three slopes are ratios of sample moments, and the limits of their denominators are nonzero (A1 (iii)), so by the continuous mapping theorem the limit of the OLS slope is $\beta_A \sigma_A^2 / (\sigma_A^2 + \sigma_1^2)$, the limit of the IV slope is $\beta_A \sigma_A^2 / \sigma_A^2 = \beta_A$, and the limit of the first-stage slope is $\sigma_A^2 / (\sigma_A^2 + \sigma_2^2)$; the ratio of the first two limits is $\varrho_1$. Theorem 1 is derived in this chapter; using another, independent measure as an instrument is standard practice in classical measurement-error theory (see Fuller 1987, §1.4).

In words: the second measure need not be more accurate than the first, as long as the two measures err independently of each other; the error in $M_{2i}$ only weakens the first stage and does not enter the limit of the IV slope. The first-stage slope estimates the reliability ratio of $M_{2i}$, $\varrho_2$, and $\varrho_2$ equals the attenuation factor $\varrho_1$ only when the two error variances are equal. The attenuation factor can be estimated by the reverse regression: the slope of $M_{2i}$ on $M_{1i}$ has the limit $\mathrm{Cov}(M_{1i}, M_{2i}) / \mathrm{Var}(M_{1i}) = \varrho_1$; when $\beta_A \neq 0$, the ratio of the OLS slope to the IV slope also estimates $\varrho_1$. A1 (ii) requires that the two measures err for different reasons: two machine labels trained on the same batch of annotations, or two coders who both read the same sarcastic message as saying the opposite, err in the same direction, and neither pair satisfies A1 (ii).

When the errors are correlated, write $\sigma_{12} = \mathrm{Cov}(e_{1i}, e_{2i})$; the covariance in the first stage becomes $\sigma_A^2 + \sigma_{12}$, so

$$\hat\beta_A^{\mathrm{IV}} \xrightarrow{p} \frac{\beta_A \sigma_A^2}{\sigma_A^2 + \sigma_{12}} = \frac{\beta_A}{1 + \sigma_{12} / \sigma_A^2}.$$

When $\sigma_{12} > 0$, the IV slope, like the OLS slope, is biased toward zero; when $\sigma_{12} > \sigma_1^2$, the IV slope is more biased than the OLS slope; since $\sigma_{12} \le \sigma_1 \sigma_2$, a second measure that meets this condition is necessarily noisier than the first; when $-\sigma_A^2 < \sigma_{12} < 0$, the absolute value of the IV slope exceeds $|\beta_A|$. Whatever the sign of $\sigma_{12}$, the ratio of the two slopes and the slope of $M_{2i}$ on $M_{1i}$ both converge to $(\sigma_A^2 + \sigma_{12}) / (\sigma_A^2 + \sigma_1^2)$, which is no longer $\varrho_1$. With only one measure, one can regress $A_i$ on $M_{1i}$ in a gold audit that represents the target population, of the kind described in Section 2.4; under classical error this slope estimates $\varrho_1$, and the full-sample OLS slope is then divided by this slope. Section 6.4 runs both cases, independent and correlated errors, on Lyra.

### 2.4 Target Population and Validation Population

Gold labels are the standard ruler used to gauge how much the cheap labels are biased, and a ruler gives a reading only where it has measured. If humans audit only the conversations the "model is least certain about," the ruler covers only the trickiest corner of the data, and the bias it measures is the bias of that corner, not of the whole; if humans audit only escalated complaints, the ruler never touches the errors in unescalated conversations, and that region is simply blank. So gold labels must correspond to the target population: you can use a stratified audit or active sampling to place the ruler strategically, but the correction must account for each record's probability of inclusion in the audit, or you will mistake one stratum's bias for the bias of the whole. A directional trap also hides here: active sampling deliberately audits the conversations the "model is least certain about," and that cluster is exactly where the model is most likely to err. The measured error magnitude is therefore systematically above the population average, and the signed mean error need not represent the population either; without reweighting by the sampling probabilities, the correction is biased, in a direction determined by how the sign of the error varies with model confidence.

::: {.assumption data-label="Representative validation"}
Given a record's sampling strata, the probability of entering the gold-standard audit is known and positive, the human labels are reliable, and the audit is not selectively missing on account of the unobserved true label.
:::

The principle that a standard ruler gives a reading only where it has measured applies equally to IT or AI measures that researchers build themselves, such as indicators of IT hiring or AI adoption extracted from job postings, resumes, or company websites. Validating a new measure takes at least two steps. The first is reconciliation with official statistics: aggregate the new measure by industry, region, or year, and compare it with the totals that statistical agencies publish on the same definitions. If the totals do not match, the new measure is not measuring the same construct, or its coverage is biased. If the totals match, that is only a necessary condition: classical errors cancel out in aggregation, so a measure whose totals match may still be very noisy at the firm level, and attenuation at the firm level has to be handled with Theorem 1 of Section 2.3. The second step is firm matching: match the firms in the new data source one by one to business registries or financial databases, and establish which firms are covered and which are not. Firms that are not covered are like records that never entered the audit, and the new measure gives a reading only for the covered part of the population. An application that measures firms' IT investment with IT labor data is in Section 5.1 of Chapter 12 (see Tambe and Hitt 2012).

### 2.5 Selective Labels

Some outcomes are by nature visible only after some prior decision has been taken, and this kind of missingness is entirely different from ordinary random loss. Take a small loan-approval scenario: the bank observes repayment only for applicants it approved, and the rejected batch never has a repayment label because they never received the money. So in the data used for training and evaluation, the column "will they default" exists only for the people the history approved, and whether they were approved was precisely a risk-based selection. The customer-service setting is the same: only conversations escalated to a human get a human satisfaction rating, and the decision to escalate deliberately picks the hard cases, so the large batch of conversations that the algorithm resolved smoothly and that never escalated have no human label.

The key is that it is the decision policy, not randomness, that determines which labels exist. If a model is trained and evaluated only in the region where the historical policy allowed the outcome to surface, the model's performance in other regions is in principle unidentified, because not a single true value is observed there. To reach those regions, you need exploration, a random audit, bounds, or extra structural assumptions to fill in the never-observed counterfactuals (missing outcomes and bounds are treated in Section 3.8 of Chapter 18 and Section 2.4 of Chapter 25). Whether the missingness of the labels counts as what statisticians call missing at random depends on what information the decision used. If the historical decision relied only on the recorded $X$, the labels are missing at random given $X$, weighting or imputation still works wherever the decision probability is positive, and the remaining difficulty is overlap. If the decision also used information that is related to the outcome but was never recorded, as in the setting Lakkaraju et al. (2017) address, missingness remains related to the outcome even given $X$. This is missing not at random, and simple imputation cannot fix it, because the part you want to impute is entangled with the mechanism that determines its missingness.

::: {.intuition}
The trap of selective labels is that they make a model look very accurate in a world filtered by past decisions, a world that omits precisely the cases the decision judged "not worth approving." A bank scorecard with an excellent AUC (area under the ROC curve) among the applicants it approved need not work among those it rejected, because the rejected applicants never entered any test set. Mistaking this post-selection accuracy for population accuracy is the most common form of self-deception with selective labels.
:::

The summary of this section is as follows: platform data undergo many rounds of selection from construct to label; machine variables cause different biases on the left and on the right; and the sampling mechanism and label quality of the validation sample are identification assumptions, not data-cleaning details.

## 3 Identification: When a Small Number of Gold Labels Is Enough

### 3.1 First Define the Gold Standard

The whole PPI machinery of "predictions for precision, labels for debiasing" rests on one premise: that the gold standard is truly gold. So before doing anything you have to define it clearly. A gold standard is not "finding another model to serve as reference," but an independent, reliable measurement protocol aligned with the target construct. None of these three words is decoration: independent means its errors cannot share a source with the machine labels being checked, or the two err together and the correction cannot see the problem; reliable means repeated measurement gives a stable result; aligned with the construct means it truly measures "satisfaction" itself, not a close relative like "polite tone." For subjective concepts, this protocol must also report annotator instructions, inter-rater agreement, adjudication, and the handling of uncertain labels. This step cannot be skimped: if the human labels are themselves systematically biased, the so-called correction just shuttles back and forth between two biased measurements without moving either toward the truth. The most common form of "gold that isn't really gold" is the shortcut of using a stronger LLM to score a weaker LLM as reference: the two are trained on similar corpora, their blind spots overlap heavily, and where the weak model errs the strong model often errs too, so this reference ruler is biased together with the ruler being checked, the correction cannot see the real problem, and independence is exactly what guards against this shared-source error.

### 3.2 Random Audit Identifies the Error Structure

A random audit can identify the error structure because it places the truth and the prediction side by side on the same batch of conversations. The randomly drawn gold sample observes $(Y_i,\widetilde Y_i,D_i,X_i)$ jointly, so the error $e_i = \widetilde Y_i - Y_i$ is no longer hidden but becomes a column you can compute directly, and regressing it on treatment and covariates gives the conditional mean of the label error. Lyra's 1,200 audits are a simple random sample from the target population, and splitting this error column by group immediately reveals the gap: an average of $0.056$ in control and $0.274$ in treatment, not far from the $0.038$ and $0.251$ over all twenty thousand conversations. The positive label bias in the treatment group cannot hide. The point is that, precisely because the sampling is random, these 1,200 records represent all twenty thousand, so the bias measured in the audit can be extrapolated back to the population. A little over a thousand records is enough because what is being estimated here is the mean of the error, not the incidence of a rare event: the sampling error of a mean shrinks steadily with the square root of the sample size, and 1,200 records already suffice to separate cleanly two group averages that differ several-fold.

### 3.3 Prediction-Powered Rectification

The basic structure of PPI is "a large volume of predictions for precision, a small number of labels for debiasing." For a parameter defined by an estimating equation, first estimate it on the large sample using predictions, then add back the average score difference between truth and prediction in the gold sample. For linear regression, with $\theta$ denoting the full coefficient vector of the regression on $(1,D_i,X_i)$ (whose element on $D_i$ is $\tau$),

$$\widehat\theta_{PPI}=\widehat\theta_{pred,all}+\big(\widehat\theta_{gold,labeled}-\widehat\theta_{pred,labeled}\big).$$

This additive expression is the prediction-powered estimator that Angelopoulos et al. (2023) give for linear regression (Algorithm 4 in version 4 of the arXiv preprint): it takes three separate OLS fits, and the difference in parentheses equals the OLS coefficients from regressing $Y_i-\widetilde Y_i$ on $(1,D_i,X_i)$ in the gold sample. The sum converges to the target coefficients when the gold sample is a random draw from the population of the full sample, as in Lyra; if the audit draws records with unequal probabilities, both gold-sample regressions must be weighted by the inverse of the inclusion probabilities. For the coefficients of a logistic regression, the paper adds the correction to the score of the estimating equation and not to the coefficients (Algorithm 3 there). If the LLM is perfect, the correction term is near zero, and the large-sample predictions provide high precision; if the LLM has a systematic bias, the gold sample estimates and corrects it. Validity comes from a representative gold sample, a known sampling mechanism, and estimating-equation correction, not from trust in the model's accuracy.

::: {.intuition}
Think of the LLM as a cheap ruler whose scale is off. Twenty thousand cheap measurements tell you the shape of the population, and a randomly drawn twelve hundred standard measurements tell you how far off the scale is. Looking only at the cheap ruler will be precisely wrong, looking only at the standard ruler will be correct but noisy, and only combining the two has a chance of getting both.
:::

This combination of the two becomes very clear in the variance, and it is worth walking through with Lyra's numbers. The gold-only estimator uses only 1,200 human labels, so its precision is limited by those 1,200, giving an SE of 0.047. PPI takes a different route: it first uses all twenty thousand LLM predictions to compute a highly precise but biased estimate, then uses the gold sample only to estimate the correction term, that is, "how far off it is." The key is that the correction term is an average of the difference between truth and prediction $Y_i - \widetilde Y_i$, and when the LLM broadly tracks the truth, the variance of this difference is far smaller than the variance of $Y_i$ itself. So PPI uses the same 1,200 labels on a quantity that fluctuates less, and obtains a tighter interval. In Lyra, PPI's SE is 0.033, about three-tenths narrower than gold-only's 0.047, while PPI pulls the naive 0.724 back to 0.418. The relationship is monotone: the more accurate the prediction, the smaller $Y_i - \widetilde Y_i$, the lower the variance of the correction term, and the closer PPI comes to the precision of "holding twenty thousand true labels." Conversely, when the prediction contains no information, the extra term in basic PPI only adds variance, and the interval ends up wider than gold-only's, the more so the noisier the prediction. To guarantee that efficiency does not fall below gold-only, multiply the prediction term by a tuning coefficient $\lambda$; in the additive form above this is $\widehat\theta_{\lambda}=\widehat\theta_{gold,labeled}+\lambda\big(\widehat\theta_{pred,all}-\widehat\theta_{pred,labeled}\big)$: $\lambda=1$ is basic PPI and $\lambda=0$ is gold-only, and since the two prediction-based estimators in the parentheses estimate the same quantity, no value of $\lambda$ introduces bias. $\lambda$ is set to the value that minimizes the asymptotic variance of the estimator, computed directly from sample quantities such as the covariance between truth and prediction; when the predictions contain no information this optimal value is zero and the estimator falls back to gold-only, so in large samples its efficiency is no lower than that of either gold-only or basic PPI. Choosing $\lambda$ from the data in this way is called power tuning, and PPI with it is called PPI++ (see Angelopoulos, Duchi, and Zrnic 2024, Sections 2.2 and 6). This is the precise meaning, in terms of variance, of "predictions for precision, labels for debiasing," and it is why PPI does not require believing in advance that the model is unbiased.

### 3.4 Model Training and Inferential Reuse

There is a lazy practice that is especially tempting and especially dangerous: using the same batch of gold labels both to train the model and to estimate the correction. The danger is double-dipping. The model has already memorized the answers of this batch of labels during training, and testing it again on the same data makes it look more accurate than on unfamiliar data, so the error measured in the audit is too small, PPI's debiasing amount is too small along with it, and the honesty of "not presupposing the model is unbiased" quietly leaks away. The safe practice is to let every observation's prediction come from a model that never used its own gold label: external training, sample splitting, or cross-fitting all work. At the same time, the model version, prompt, temperature, and post-processing must be fixed and recorded, or you cannot even say "which model was tested." The practice of cross-fitting is very concrete: split the data into K folds, and each fold's prediction comes from a model trained only on the remaining folds, so no one scores its own gold label, and only then is the error measured in the audit the model's true performance on unfamiliar data, rather than its score for memorizing the answers.

### 3.5 Treatment-Induced Measurement

When treatment changes how people speak, the length of the record, or the probability of being audited, the measurement process itself becomes a treatment channel. This is the root of all of Lyra's troubles, and it is worth slowing down to see it clearly. Imagine two conversations with identical true satisfaction: one from an agent using the AI copilot, with more complete and polished phrasing, and the other from an agent without it, with plain phrasing. The LLM reads "complete and polished" as "more satisfied," so it gives the former a higher score. The problem is not that the model misjudges one particular conversation, but that it looks at the treatment group as a whole through more lenient glasses: the same model, applied to the two groups, becomes two rulers with different scales. Lyra's LLM stretches in exactly this way: over all twenty thousand conversations, the average error is only $0.038$ in the control group but $0.251$ in the treatment group. The same model's scale differs nearly sevenfold between the two groups, and this difference falls exactly on the step that the causal contrast subtracts.

For this reason, the defense "I used the same model on both groups, so it's fair" does not hold. The same model, when the text style is changed by treatment, gives exactly a reading that stretches with the group, and this is how differential error arises. Detecting differential error requires checking the machine labels against the truth separately within the two groups to see whether the error is the same size; the audit that supplies the truth can be a simple random sample, as in Section 3.2, or can be stratified by treatment (a treatment-stratified audit).

::: {.intuition}
Compare it to an ordinary blood-pressure-cuff calibration. If the cuff reads 5 high for everyone, that 5 is subtracted out in a group comparison, harmless. But if it reads 10 extra specifically for people who just finished running and have a high heart rate, and treatment happens to make one whole group go running, then the difference in readings between the two groups mixes in the instrument's reaction to treatment. That the measurement process becomes a treatment channel is exactly this.
:::

### 3.6 Logging and Observation Selection

Something happening does not mean it was recorded. Lyra's system is more inclined to keep conversations that are less satisfied or come from treatment, and dropping records all the way down, in the end only $24.2\%$ of conversations enter a certain class of operational log. This is like a funnel: what goes in is all conversations, and what comes out is a filtered handful. If the research reads only this log, the target population has unknowingly shrunk from "all conversations" to "recorded conversations," and the means of the two generally do not match. The remedy is either to redefine the estimand and honestly admit that you are estimating the effect on selected conversations, or to reweight each record inversely by the known logging probability, statistically filling back the batch that was dropped. But there is one situation that even weighting cannot save: if whether a conversation enters the log depends on its own unobserved satisfaction, then the population mean cannot be point-identified from observed logs alone, because what determines whether it stays or goes is exactly the quantity you want to estimate. Lyra's log is of this kind, because the probability that a conversation enters the log depends on its true satisfaction. The principle of weighting is not hard: give each recorded conversation the reciprocal of its probability of entering the log, letting it speak on behalf of the similar conversations that were not recorded, so the rarer the record, the larger the weight it receives. But for this reciprocal weight to be usable, the premise is that the logging probability is estimable and does not depend on the outcome itself, and this is exactly what the worst case above lacks.

### 3.7 The Testable and Untestable Parts

Here a line must be drawn to distinguish what the gold sample can and cannot prove. What it can prove is all inside the gold sample: since truth and prediction are paired there, you can check calibration, group-specific error, residual patterns, and model drift, all questions the label pairs can answer on their own. What it cannot prove is all in the places the gold sample cannot reach: those events that never entered the log have no shadow at all in the gold sample, so a question like "does the logging systematically drop a whole class of events" cannot be answered by it; likewise, whether the human labels represent the construct, and whether the policy quietly changed the observation process after the model was deployed, must rely on institutional evidence or extra audits, and expecting a proof to grow automatically out of the existing label pairs is unrealistic. As a contrast of what can and cannot be checked: whether the model is systematically high on the treatment group, a pair in the gold sample tells you, and this is checkable; but if there is a whole class of conversations so angry that they hang up directly and never leave a transcript, they do not even qualify to enter the gold sample, and this kind of dropped record is a dark spot the label pairs can never illuminate. Keeping this line firmly in mind saves a lot of overreaching inference of the "my calibration is very good so the measurement is fine" kind.

### 3.8 Annotator Disagreement Is Information, Not Just Noise

Annotator disagreement is often treated as noise to be averaged away, but it is mostly information. LLM labels are often trained or calibrated on a small number of human annotations, and humans need not have a unique answer for subjective concepts like ambiguity, toxicity, quality, or intent. Take a small toxicity example: for a slightly sarcastic comment, three of five annotators judge it toxic and two judge it harmless. The majority vote records "toxic" and casually throws away that three-to-two split. But this split is itself a fact: this comment really does sit in an ambiguous zone, and different but equally reasonable readers read out different meanings. Compressing it into a majority vote is to declare the construct clear, when the truth is that the construct itself carries heterogeneity. The same is true for quality judgments: for the same answer, a strict reviewer gives three stars and a lenient one gives five, and that two-star gap is not that someone misjudged, but that "what counts as good" varies from person to person.

So three situations must be kept apart: first, random annotation noise, where an annotator makes a momentary slip and averaging is the right response; second, systematic subgroup disagreement, where annotators from one background systematically differ from those of another, which is real construct heterogeneity that averaging hides; third, genuinely set-valued labels, where there simply is no unique answer. A report therefore cannot stop at a single agreement coefficient (Cohen's kappa for two annotators, Fleiss' kappa or Krippendorff's alpha for more); it should at least give the annotation protocol, the number of annotators per sample, the adjudication rule, the group-specific confusion matrix, and whether the downstream estimate changes when the aggregation rule is switched. In particular, when treatment changes the text style so that annotators disagree to different degrees in the two groups, the measurement process again becomes treatment-dependent; this is the same issue that Section 3.5 discusses.

::: {.intuition}
Treating disagreement as noise is like forcibly reporting a bimodal distribution as its mean: the number is computed, but the most important fact, that "two camps hold opposite ends," is smoothed away by the mean. A majority vote is not measuring truth; it is forcibly manufacturing consensus for a question that had none.
:::

### 3.9 Data Provenance and a Reproducible Empirical Chain

High-standard AI measurement must withstand others rechecking it from scratch, and this requires a provenance table that pins down every link like a lab notebook: which system recorded the raw event and when, which filters it passed through, which model version, prompt, temperature, and post-processing were used, how the gold labels were drawn, and at what point in time the final variable was frozen. Any item that quietly changes may bury an invisible regime break in the data, and afterward the accounts can never be reconciled. A concrete picture is this: between two data extractions, the model behind the API was silently swapped to a new checkpoint, all scores after a certain date were lifted a notch, and because you did not record the version, you misread this purely measurement jump as a real rise in user satisfaction, and when you want to go back and verify, you cannot even answer "which model gave these scores."

What must especially be guarded against is that a reproducible model does not mean reproducible measurement. The model behind an API may update without your knowledge, the same prompt in a different context gives a different result, and one change to the privacy policy changes even the inputs fed in. When saving the entire model snapshot is impractical, the next best is to at least save the raw inputs, the full call parameters, hashes, sampled audits, and calibration outputs, so that later people can at least reconstruct the measurement error, rather than clutching only that bare column of scores in the final CSV without knowing how it came to be.

## 4 Estimation: From Naive Substitution to Valid Correction

### 4.1 Naive Plug-In

Directly using $\widetilde Y$ to replace $Y$ is the laziest move, and also the most dangerous. It quietly assumes that the machine error is mean-zero under the target estimating equation, that is, that the ruler has no systematic bias. Section 1 already played out how this assumption collapses: reporting a nice overall RMSE does not test this condition at all, because RMSE mixes the two groups' errors together and averages them, and a treatment group biased high and a control group biased low can both be covered by a moderate small RMSE, while what is fatal is exactly that averaged-away across-group gap. More precisely, for naive plug-in to hold, what is needed is not "small error" but that the error's weighted mean under the target estimating equation is zero; an error with a very small absolute value that happens to point in the same direction as treatment or the score can still bias the coefficient, whereas a very large but completely random error is harmless. Moving attention from "how large the error is" to "what the error is correlated with" is the first step in using machine labels well.

### 4.2 Gold-Only Estimation

Using only human labels is the most transparent practice, because it does not touch that biased machine ruler at all. Lyra's gold-only treatment coefficient is $0.422$ with an SE of $0.047$, essentially unbiased, landing right by the oracle's $0.419$. The cost is that it throws away all 18,800 observations that have a prediction but no gold label, and the precision is discounted accordingly: the SE of $0.047$ is about four times the oracle's $0.012$. In other words, gold-only trades away precision for correctness, and the entire point of PPI's existence is to want to pick back up this large handful of cheap information that was thrown away, without paying with correctness. It is worth appreciating what this fourfold means: the SE shrinks with the square root of the sample size, and to catch gold-only up to the oracle's precision by piling on human labels alone, you would have to expand the 1,200 records more than tenfold, an absurdly high cost, which is exactly the value of PPI taking the shortcut with cheap predictions.

### 4.3 PPI and Uncertainty Propagation

Lyra's PPI estimate is $0.418$ with a bootstrap SE of $0.033$, achieving two things at once: it pulls the naive $0.724$ back near the oracle, and it is more precise than gold-only, whose SE is $0.047$. Section 3.3 has already explained, in terms of variance, why it can be more precise; here we add the point where practice most often goes wrong, namely uncertainty propagation. Those twenty thousand LLM predictions are not constants that fell from the sky; they come with their own sampling error. If you treat the trained labels as error-free fixed values and compute robust SEs only for the second-stage regression, the reported interval will be falsely precise. The correct practice is to bootstrap by resampling the large prediction sample and the small gold sample together, so that the variability from both sources enters the final SE. The gold sample is itself part of the twenty thousand. In each replication, this chapter's script therefore resamples the 1,200 audited and the 18,800 unaudited conversations separately, with replacement, and joins them into the full sample, so that a resampled audited conversation enters both the full sample and the gold sample, as in the data. The script uses 50,000 replications and seed 1112. Setting the three SEs side by side is the most intuitive comparison: the oracle has all the true labels, and its $0.012$ is the ceiling of precision; gold-only has only 1,200 true labels and an SE of $0.047$; PPI borrows twenty thousand predictions to supply more information and brings the SE down to $0.033$, between gold-only and the oracle. It is clearly tighter than relying on true labels alone, and it does not mislead anyone with false precision as the naive estimate does.

### 4.4 Stratified Audit and Weighting

If the platform does not sample uniformly but stratifies by treatment, language, merchant size, or model confidence, the correction follows the stratification too: estimate a correction within each stratum, then aggregate the corrections using each stratum's weight in the target population. The benefit is that you can oversample rare failures, concentrating the audit effort where problems are most likely and diagnostic value is highest. But one rule must not be broken: the analysis must keep track of each record's inclusion probability throughout, or the oversampled rare cases will quietly swap your estimand for another one. Stratified sampling turns "where to spend the audit" into a design problem, and the optimal solution to that problem is the subject of Section 4.7. As a concrete example of stratification: if Lyra is worried about differential error in the treatment group, it can draw the audit in two strata defined by treatment, weight the gold sample by the inverse of each stratum's inclusion probability, and estimate the rectifier in a single weighted estimating equation. The correction to the treatment coefficient is then the difference between the two strata's errors after controlling for $X$; it is not, as it would be for a population mean, an average of the two strata's corrections weighted by their population shares. How many records to draw in each stratum depends not on the size of the stratum's mean error but on how dispersed the rectifier is within it. In Lyra, the errors of the two groups are about equally dispersed, so the two strata should receive roughly equal numbers of audits, with no tilt toward the treatment group; only when one group's errors are clearly more dispersed is it worth sampling more heavily in that group.

IT or AI measures that researchers build themselves are also handled with this section's logic of stratification and weighting. A new data source is often skewed toward certain kinds of firm: large firms and technology firms leave more online traces of hiring and resumes. The firm matching of Section 2.4 gives the share of firms covered in each industry-by-size stratum; the coverage share plays the role of this section's inclusion probability, and the covered firms are weighted by the inverse of the coverage share. Weighting by coverage share requires that, within a stratum, whether a firm is covered be unrelated to that firm's IT investment, which corresponds to the clause in the box of Section 2.4 that the audit "is not selectively missing on account of the unobserved true label"; if, within a stratum, the more IT-intensive firms are more likely to be covered, the weighting corrects only the proportions across strata. The weighted totals should match the official statistics; the remaining gap may come from coverage bias within strata, differences in statistical definitions, or measurement error that does not average to zero, and each of these must be checked separately. If the same construct has another measure from an independent source, Theorem 1 of Section 2.3 can also undo the attenuation caused by classical error.

### 4.5 Drift Monitoring

One validation is just a snapshot of the measurement at this moment. Models will upgrade, the user mix will change, and platform policy will adjust, so the bias measured accurately yesterday need not still be accurate today. The sound practice is to keep rolling random audits by version and time, define in advance which quantities the drift metrics should watch, and once the measurement rule changes, treat it as a regime change in the data-generating process rather than handing it to an ordinary time fixed effect in the hope that it will be absorbed automatically. A change in the measurement rule directly breaks the implicit premise that "the same number represents the same thing at different times," and a time fixed effect absorbs the change only when the change shifts every unit's score by the same amount; a shift that differs between the treatment and control groups, or a change of scale, stays in the treatment coefficient.

### 4.6 Binary Labels, Misclassification, and the Causal Contrast

Many digital traces are not continuous scores but binary labels like churn, fraud, toxicity, or adoption. Let the true state be $Y\in\{0,1\}$ and the observed label be $\widetilde Y$. The false-positive rate and false-negative rate are, respectively,

$$\mathrm{FPR}_d=P(\widetilde Y=1\mid Y=0,D=d),\qquad
\mathrm{FNR}_d=P(\widetilde Y=0\mid Y=1,D=d).$$

If the misclassification rates do not change with treatment, the observed group difference is usually compressed; but as long as $\mathrm{FPR}_1\neq\mathrm{FPR}_0$ or $\mathrm{FNR}_1\neq\mathrm{FNR}_0$, the direction of the bias can be arbitrary.

A small binary example makes this concrete. Suppose some feature actually slightly harms satisfaction: the true satisfied share is $55\%$ in control and $50\%$ in treatment, so the true effect is $-5$ percentage points. The observed satisfied share is given by $P(\widetilde Y=1\mid D=d)=P(Y=1\mid D=d)(1-\mathrm{FNR}_d)+P(Y=0\mid D=d)\,\mathrm{FPR}_d$. If both error rates of the classifier are $10\%$ in control, the observed share is $0.55\times0.9+0.45\times0.1=0.54$. But, as in Lyra, the phrasing in the treatment group is more complete, so the classifier more readily labels truly dissatisfied customers as satisfied: $\mathrm{FPR}_1$ rises to $30\%$ (with $\mathrm{FNR}_1$ still $10\%$), and the observed share becomes $0.50\times0.9+0.50\times0.3=0.60$. So the observed group difference is $+6$ percentage points while the truth is $-5$: a feature that lowers satisfaction is reported as significantly raising it, and the sign is entirely flipped. What makes this deadly is that pooled accuracy or F1 (the harmonic mean of precision and recall) reveals none of it, because it pools the two groups' errors and averages them away. This is exactly why the confusion matrix must be reported by treatment group, rather than giving only an overall accuracy or F1 score.

When the validation sample can identify each group's misclassification matrix, you can do a matrix inversion on group prevalence; but if sensitivity and specificity are close to the indistinguishable boundary, the inversion is extremely unstable. Here the honest practice is to report the effect bounds induced by the confidence region of the misclassification rates, rather than giving a seemingly precise corrected point estimate.

### 4.7 Audit Allocation Is a Statistical Design Problem

With a human-annotation budget held fixed, a simple random audit need not be the most cost-effective way to spend it. The reasoning is plain: if some rare class, some particular language, or the treatment group's error has the largest effect on the target parameter, spreading the audit evenly across every stratum is a waste, and the money should be piled onto the stratum that matters most. As for how to pile it, the classic Neyman allocation gives the answer. Let stratum $h$ have population weight $W_h$, target-score standard deviation $S_h$, and per-audit cost $c_h$; the cost-adjusted optimal allocation satisfies

$$n_h\propto \frac{W_hS_h}{\sqrt{c_h}}.$$

This formula is actually a very understandable little account. The $W_h$ in the numerator says: the more heavily this stratum weighs in the population, the greater its bias's effect on the final number, and the more it should be audited. The $S_h$ in the numerator says: the more uneven this stratum's target score, the more a few audits fail to pin down its uncertainty, and the more it should be audited; conversely, a stratum highly consistent inside is understood after a few audits, and more investment is a waste. The $\sqrt{c_h}$ in the denominator says: the more expensive each audit in this stratum, the fewer samples the same money buys, and the less it should be audited, and since cost enters through a square root, the penalty on expensive strata is decreasing. Putting the three together, the conclusion is to invest the audit in the stratum that is "large in share, messy inside, and cheap." As a contrast: with a large and noisy treatment group and a small and tidy never-treated group before you, the budget clearly should be pressed onto the former. There is one more meaning to make explicit: if your goal is the treatment effect rather than overall prediction accuracy, the $S_h$ in the formula should not be computed by prediction precision but defined by the rectifier's contribution to the treatment score, and whoever contributes more to the variance of the causal contrast should get more audits. Finally, a reminder: active learning that samples by model uncertainty can feed the model itself better, but it does not automatically improve the precision of the causal estimand; and once it fails to record inclusion probabilities, it will also casually destroy the representativeness of the validation sample, bending the standard ruler of Section 2.4.

::: {.intuition}
Think of it as assigning quality inspectors. A high-output line needs more people because its defects directly drag down the overall pass rate; a line whose quality swings needs more people because a few spot checks cannot pin it down; and a line where each inspection is especially laborious needs fewer people because the same labor can check more elsewhere. Neyman allocation is nothing more than twisting these three intuitions into a single proportionality.
:::

### 4.8 Measurement Invariance, Drift, and Versioning

Any cross-period comparison quietly assumes one thing: that the same recorded value represents the same construct at different times, which is measurement invariance. Once this assumption breaks, a time trend in the metric may be purely the measurement drifting rather than the world changing. And platform metrics happen to be the least stable, with the UI, logging schema, model version, and user mix all moving. LLM labels in particular must be watched, and the model identifier, prompt, temperature, decoding rule, input cleaning, and call time should all be stored; keeping only the final labels makes the measurement process unreproducible.

Drift monitoring cannot look only at the prediction distribution. At a minimum it needs to check covariate drift, label drift, and error drift together. The first two can be seen from the large-sample logs; the third must rely on continuous gold audits. The distinction among the three is worth remembering: covariate drift is that the inputs fed in changed, label drift is that the distribution of scores spat out changed, and error drift is that the relationship between scores and truth changed, and only the last directly threatens the estimand, and it happens to be the only one that cannot be detected without seeing the truth, which is also why watching only the prediction distribution misses the most fatal kind. If the treatment rollout and the model upgrade happen at the same time, and the upgrade shifts the scores of the treatment and control groups by different amounts, the version change is itself differential measurement and cannot be absorbed automatically by time fixed effects. Feasible designs include freezing the main-analysis model, running the old and new versions on an overlapping sample, building a bridge sample, and folding the calibration difference before and after the version switch into the final uncertainty.

## 5 Anchor Papers

### 5.1 Lakkaraju et al. (2017)

::: {.case}
Paper: "The Selective Labels Problem: Evaluating Algorithmic Predictions in the Presence of Unobservables," KDD.

Method: analyzes the problem of model evaluation when historical human decisions determine whether the outcome is observable, and uses the differences in leniency across decision-makers to compare a model with them. Starting from the cases approved by the most lenient decision-maker, the method (contraction) withdraws the approvals that the model rates riskiest until the approval rate equals that of a stricter decision-maker, and then compares the two failure rates without imputing any unobserved outcome. The comparison reaches only approval rates up to that of the most lenient decision-maker.

Data: uses high-stakes settings such as judicial decisions to illustrate the selective-label problem, where outcomes are observed only for those permitted to act.

Result: in regions where the historical policy never took a certain action, prediction quality cannot be evaluated with ordinary held-out labels.

Limitation: exploiting decision-maker heterogeneity requires a corresponding assignment and exclusion argument, and not all judge variation can be automatically treated as exogenous.
:::

### 5.2 Wang, McCormick, and Leek (2020)

::: {.case}
Paper: "Methods for Correcting Inference Based on Outcomes Predicted by Machine Learning," Proceedings of the National Academy of Sciences.

Method: uses an independent labeled sample (the testing set in the terms of the paper) to estimate the relationship between the predicted outcome and the true outcome, and then uses that relationship to correct the bias and uncertainty of a downstream regression run on data in which the true outcome is not observed (the validation set in the terms of the paper).

Data: the paper uses simulations and applications to show the error propagation when predicted outcomes enter statistical inference directly.

Result: treating predictions as the truth produces biased coefficients and overly narrow intervals; a correction based on the relationship estimated in the labeled sample reduces the bias and improves the estimated standard errors.

Limitation: the correction depends on the comparability of the labeled sample and the target population, and revalidation is needed under distribution shift.
:::

### 5.3 Angelopoulos et al. (2023)

::: {.case}
Paper: "Prediction-Powered Inference."

Method: combines arbitrary black-box predictions with a small number of gold labels, and through rectification constructs valid intervals for means, quantiles, and regression parameters.

Data: covers many kinds of tasks including census, remote sensing, genomics, astronomy, and ecology.

Result: the more accurate the prediction, the narrower the interval usually is; even if the predictor is biased, as long as the gold sample is well designed, rectification still guarantees inferential validity.

Limitation: the sampling and quality of the gold labels are still the foundation. If the validation set enters selectively or comes from a different population, the PPI formula will not automatically fix transportability.
:::

## 6 A Full Walkthrough on the Lyra Data

### 6.1 Data Generation

Lyra has 20,000 conversations, 1,200 of which obtain gold labels via a random audit. The LLM's average error is $0.038$ for control and $0.251$ for treatment.

```r
true_satisfaction <- 3 + 0.40*treatment + 0.55*x + rnorm(N, sd=0.80)
llm_satisfaction <- true_satisfaction + 0.30*treatment - 0.20*x +
  rnorm(N, sd=0.55)
gold[sample.int(N, 1200)] <- 1L
```

![Human satisfaction against LLM labels for the 1,200 audited conversations. Both groups line up overall along the 45-degree line, but the treatment observations sit systematically above the line; this differential error enters the across-group causal contrast directly.](assets/fig/fig_19_label_error.svg)

### 6.2 Four Estimates

```r
b_naive <- coef_ols(dat$llm_satisfaction, X)
b_gold <- coef_ols(dat$true_satisfaction[g], X[g,])
b_pred_gold <- coef_ols(dat$llm_satisfaction[g], X[g,])
b_ppi <- b_naive + (b_gold - b_pred_gold)
```

| Estimator | Treatment coefficient | SE |
|---|---:|---:|
| Oracle true outcome | 0.419 | 0.012 |
| LLM label naive | 0.724 | 0.014 |
| Gold labels only | 0.422 | 0.047 |
| PPI rectified | 0.418 | 0.033 |

The first three standard errors are classical OLS standard errors, which assume homoskedastic errors; the fourth is the bootstrap standard error of Section 4.3.

![Four estimates of the same treatment effect. Using LLM labels directly gives a precise but severely inflated coefficient; gold-only is correct but wider; PPI uses large-sample predictions plus a gold correction to return near the oracle. The dashed line marks the true effect of 0.40 set in the DGP; the error bars are 95% intervals.](assets/fig/fig_19_logging_funnel.svg)

### 6.3 The Overall Reconciliation

The real lesson is not that "machine labels cannot be used," but that predictions cannot be treated as observed truth. The small SE of the naive estimate $0.724$ reflects only the large number of machine labels (twenty thousand), not the labels' differential bias with respect to treatment. The random audit uncovers the error; gold-only gives $0.422$ and PPI gives $0.418$, both close to the oracle's $0.419$.

### 6.4 Two Noisy Measures: Attenuation and the Second Measure as an Instrument

This section takes Theorem 1 of Section 2.3 to Lyra. Satisfaction moves to the right-hand side of the regression: Lyra wants to know how many more USD a customer spends within 90 days for each additional point of a conversation's true satisfaction $A_i$. For $A_i$, the section reuses the true satisfaction of the twenty thousand conversations of Section 6.1 ($\sigma_A^2$ is 1.054), and the outcome is a newly constructed $Y_i = 40 + 12 A_i + \varepsilon_i$, where $\varepsilon_i$ has a standard deviation of 25 USD and the true slope $\beta_A$ is 12 USD per point. $M_{1i}$ is the satisfaction coded by the LLM, with an error standard deviation of 0.70; $M_{2i}$ is the score coded by humans, with an error standard deviation of 0.55. In the main variant the two errors are independent of each other; in the correlated variant the correlation between the two errors is 0.6, as when the LLM and a human coder read the same sarcastic message as meaning the same wrong thing. This section does not reuse the LLM label of Section 6.1, because that label's error varies with treatment and baseline complexity and is not classical error. Seed 173001 generates the registered sample, and the 1,000 Monte Carlo replications use seeds 173101 to 174100; each replication resamples the twenty thousand values of $A_i$ with replacement and draws new $\varepsilon_i$ and new measurement errors.

```r
source("added_fns.R")                               # ols_hc, iv_two_measures, ratio_delta
lyra <- readRDS("lyra_labels.rds")                  # stored by 01_dgp.R
d <- gen_two_measures(lyra$true_satisfaction, beta = 12, sd_eps = 25, sd_u1 = 0.70,
                      sd_u2 = 0.55, rho = 0.6, seed = 173001, intercept = 40)
fit <- list(ols = ols_hc(d$y, d$m1),                          # Y on M1
            iv = iv_two_measures(d$y, d$m1, d$m2),            # M2 instruments M1
            iv_corr = iv_two_measures(d$y, d$m1, d$m2_corr),  # errors correlated
            ratio = ratio_delta(d$y, d$m1, d$m2),             # OLS / IV, delta-method SE
            ratio_corr = ratio_delta(d$y, d$m1, d$m2_corr),
            first = ols_hc(d$m1, d$m2))                       # first stage
round(sapply(fit, function(f) c(est = f$est, se = f$se,       # 95% interval: est +- 1.96 se
                                lo = f$est - 1.96 * f$se, hi = f$est + 1.96 * f$se)), 3)
round(c(cor_m1_m2 = cor(d$m1, d$m2), F_first = (fit$first$est / fit$first$se)^2,
        se_from_truth_iv_corr = (fit$iv_corr$est - 12) / fit$iv_corr$se), 3)

r <- readRDS("res_two_measures.rds")                # 04_two_measures.R, 1,000 replications
round(c(var_A = r$var_x, varrho_1 = r$lambda, plim_ols = r$plim$ols,
        plim_iv_corr = r$plim$iv_corr, ratio_corr_limit = r$lambda_corr_dgp), 3)
round(sapply(r$mc[c("ols", "iv", "iv_corr", "lambda_hat")],
             function(s) c(mean = s$mean, mcse = s$mcse)), 3)
round(sapply(r$mc[c("ols", "iv", "iv_corr")], function(s) c(cover = s$cover)), 3)
```

| Estimator | Slope (USD per point) | SE | 95% CI | Monte Carlo mean | Monte Carlo coverage |
|---|---:|---:|---:|---:|---:|
| OLS on $M_1$ | 8.22 | 0.14 | [7.94, 8.50] | 8.19 | 0 |
| $M_2$ as instrument | 12.20 | 0.20 | [11.81, 12.59] | 11.99 | 0.950 |
| $M_2$ as instrument, correlated errors | 9.93 | 0.16 | [9.61, 10.24] | 9.84 | 0 |

OLS gives 8.22, right next to the attenuated limit $\varrho_1 \beta_A$ = 8.19; computed from the DGP variances, $\varrho_1$ is 0.683. Using $M_{2i}$ as an instrument gives 12.20, and the interval covers 12. A single draw is only a snapshot, and the conclusion rests on the Monte Carlo: over 1,000 replications the mean of the IV slope is 11.99, and the share of 95% intervals that cover the truth is 0.950; the mean of the OLS slope is 8.19, and in none of the 1,000 replications does its interval cover 12. The first-stage slope is 0.788, the F statistic is about 23,011, and the correlation between $M_{1i}$ and $M_{2i}$ is 0.731, so no weak-instrument problem arises; by Theorem 1, the first-stage slope estimates $\varrho_2$, not 0.683. The ratio of the OLS slope to the IV slope gives a data-based estimate of the attenuation factor, 0.674 (SE 0.009), which is less than one standard error from 0.683; in the Monte Carlo the mean of this ratio is 0.683.

With correlated errors, the IV slope is 9.93, which is 12.8 standard errors below the true value of 12, and the interval excludes the truth; 9.93 sits right next to the limit of 9.84 given by the formula in Section 2.3 and, like OLS, is biased toward zero; the Monte Carlo mean is 9.84, and in none of the 1,000 replications does the interval cover 12. The only reason IV is still closer to the truth than OLS in the correlated variant is that $\sigma_{12} = 0.6 \times 0.70 \times 0.55$ is smaller than $\sigma_1^2 = 0.70^2$, that is, 0.6 × 0.55 is smaller than 0.70; when the second measure is noisier and the errors point strongly in the same direction, IV is more biased than OLS, so "having a second measure is always better than having none" does not hold. In the correlated variant the ratio of the two slopes is 0.828; it estimates $(\sigma_A^2 + \sigma_{12}) / (\sigma_A^2 + \sigma_1^2)$ = 0.832, not 0.683, and reading the ratio as the attenuation factor would understate the attenuation. The twenty thousand conversations make the three SEs only 0.14 to 0.20, so biases of 2 to 4 USD amount to somewhere between a dozen and twenty-odd standard errors; in small samples, the differences among the three estimates would not be this sharp.

## 7 Failure Modes and Robustness

First, construct mismatch. A model accurately predicting "polite tone" does not mean it measures satisfaction. You should write the construct definition before modeling and align the audit protocol with it.

Second, nonrepresentative gold sample. Auditing only the most extreme or most uncertain cases changes the target of the correction. If a stratified design is used, the sampling weights must be saved.

Third, label leakage. If the prompt or the model input contains treatment-specific metadata, the label mechanically encodes treatment and produces a differential error like Lyra's. You should do blinded labeling and input ablation.

Fourth, model drift. Model upgrades, prompt changes, and shifts in the platform's user mix all invalidate the old validation. The version number and the audit date should enter the reproduction record like the data date.

Fifth, selective logging. Events that never entered the log cannot be corrected from recorded data alone. Random instrumentation audits and system-level reconciliation are more fundamental than statistical imputation.

Sixth, neglected error propagation. The first-stage uncertainty of generated outcomes, regressors, or treatments must enter the final SE; robust SEs for the second-stage regression alone are not enough. How first-stage error propagates into the second-stage variance is worked out in Section 3.6 of Chapter 7 and Section 4.4 of Chapter 10.

Finally, prediction and causal identification are two different things. PPI can correct outcome measurement, but it will not make an endogenous treatment exogenous. The assignment mechanism is still determined by the research design of Chapter 18.

What to report about the measurement itself is listed at the end of the reporting standards in Section 5.8 of Chapter 37.

## 8 Further Reading

::: {.readings}
Required reading:

- Lakkaraju et al. (2017). Understand why selective labels are not ordinary test-set missingness.
- Wang, McCormick, and Leek (2020). Understand the bias and correction after predicted outcomes enter inference.
- Angelopoulos et al. (2023). Understand the unified framework of predictions plus gold-label rectification.

Further reading:

- Fuller (1987). Classic measurement-error theory.
- Wei (2021). Selective-label learning in online decision environments.
- Gu and Zhu (2021). Trust on platforms and transactions moved off the platform (disintermediation).
:::

::: {.apa-refs}
- Angelopoulos, A. N., Bates, S., Fannjiang, C., Jordan, M. I., & Zrnic, T. (2023). Prediction-powered inference. *Science, 382*(6671), 669-674. https://doi.org/10.1126/science.adi6000
- Angelopoulos, A. N., Duchi, J. C., & Zrnic, T. (2024). *PPI++: Efficient prediction-powered inference* (arXiv:2311.01453v2). arXiv. https://doi.org/10.48550/arXiv.2311.01453
- Fuller, W. A. (1987). *Measurement error models*. Wiley.
- Gu, G., & Zhu, F. (2021). Trust and disintermediation: Evidence from an online freelance marketplace. *Management Science, 67*(2), 794-807. https://doi.org/10.1287/mnsc.2020.3583
- Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J., & Mullainathan, S. (2017). The selective labels problem: Evaluating algorithmic predictions in the presence of unobservables. In *Proceedings of the 23rd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 275-284). https://doi.org/10.1145/3097983.3098066
- Tambe, P., & Hitt, L. M. (2012). The productivity of information technology investments: New evidence from IT labor data. *Information Systems Research, 23*(3, Part 1 of 2), 599-617. https://doi.org/10.1287/isre.1110.0398
- Wang, S., McCormick, T. H., & Leek, J. T. (2020). Methods for correcting inference based on outcomes predicted by machine learning. *Proceedings of the National Academy of Sciences, 117*(48), 30266-30275. https://doi.org/10.1073/pnas.2001238117
- Wei, D. (2021). Decision-making under selective labels: Optimal finite-domain policies and beyond. *Proceedings of Machine Learning Research, 139*, 11035-11046.
:::
