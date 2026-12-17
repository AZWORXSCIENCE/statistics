# Hypothesis Testing (`statistics.inference.hypothesis-tests`, v0.1.0)

## 1. Null and Alternative Hypotheses, Test Statistics, and Critical Regions

Statistical hypothesis testing evaluates how compatible observed sample data are with a baseline mathematical conjecture—the **null hypothesis ($H_0$)**, typically representing no shift or no group difference (e.g., $H_0: \mu = \mu_0$)—relative to a competing **alternative hypothesis ($H_a$)**. A **two-tailed test** ($H_a: \mu \ne \mu_0$) detects departures in either direction and serves as the scientific default unless prior theory justifies a single direction. A **one-tailed test** ($H_a: \mu > \mu_0$ or $H_a: \mu < \mu_0$) must be specified *before* inspecting data; switching from two-tailed to one-tailed after peeking at the sample sign doubles the true Type I error rate.

A **test statistic** ($Z$ or $T$) maps sample discrepancy onto a standardized reference distribution known under $H_0$. Given a pre-specified **significance level** $\alpha \in (0, 1)$ (commonly 0.05 or 0.01 as a pragmatic convention, not a scientific law), **critical values** partition the statistic's range into rejection and non-rejection regions. For two-sided normal and Student's t tests, **exact test–CI duality** holds: $H_0: \mu = \mu_0$ is rejected at level $\alpha$ if and only if $\mu_0$ lies outside the $100(1 - \alpha)\%$ two-sided confidence interval.

## 2. What a p-Value Is and What It Is Not (ASA 2016 Principles)

A **p-value** is the probability, computed assuming $H_0$ and all auxiliary model assumptions hold, of observing a test statistic at least as extreme as the value actually observed:
$$p = P(\text{test statistic at least as extreme as observed} \mid H_0 \text{ and model assumptions}).$$
Following the **American Statistical Association Statement on p-Values** (Wasserstein & Lazar, 2016) and *Moving to a World Beyond "p < 0.05"* (Wasserstein, Schirm, & Lazar, 2019), four foundational interpretive rules apply:

1. **A p-value is NOT the probability that $H_0$ is true** ($P(\text{data} \mid H_0) \ne P(H_0 \mid \text{data})$), nor the probability that observed data arose by random chance alone.
2. **Failing to reject $H_0$ does NOT prove $H_0$ is true**: A large p-value means only that the observed data are not strongly incompatible with $H_0$, often because sample size is small or measurements are noisy.
3. **Statistical significance is NOT practical importance**: Because $Z = (\bar{x} - \mu_0)/(\sigma/\sqrt{n})$ scales with $\sqrt{n}$, a physically negligible shift $\delta = 0.2$ ($\sigma = 12.0$, Cohen's $d = 0.0167$) yields $z = 2.6352$ and $p = 0.0084$ at $n = 25{,}000$—statistically below 0.01 yet practically trivial.
4. **Full transparency over selective reporting**: Running undisclosed tests, stopping data collection once $p < 0.05$, or filtering subsets selectively (*p-hacking*, *data dredging*) invalidates p-value calibration and inflates false literature claims. Researchers must report exact p-values, confidence intervals, effect sizes, assumption checks, and the full count of analyses conducted.

## 3. Error Matrix, Statistical Power, and Effect Sizes

In the Neyman–Pearson (1933) decision framework, two mutually exclusive error types govern test design:

| Decision \ Underlying Reality | $H_0$ Is True | $H_0$ Is False ($H_a$ True) |
| :--- | :--- | :--- |
| **Reject $H_0$** | **Type I Error** (False Positive), probability $\alpha$ | **Correct Detection (Power)**, probability $1 - \beta$ |
| **Fail to Reject $H_0$** | **Correct Retention**, probability $1 - \alpha$ | **Type II Error** (False Negative), probability $\beta$ |

**Statistical Power** ($1 - \beta$) is the pre-study probability of rejecting $H_0$ when a specific true effect $\delta \ne 0$ holds. Power increases with larger sample size $n$, larger effect magnitude $|\delta|$, smaller noise $\sigma$, and larger $\alpha$ (at the cost of higher false-positive risk). **Effect sizes** summarize practical magnitude independently of $n$: one-sample **Cohen's d** $= (\bar{x} - \mu_0)/s$, two-sample Cohen's d $= (\bar{x}_1 - \bar{x}_2)/s_p$, and small-sample bias-corrected **Hedges' g** $= d \cdot \bigl(1 - \frac{3}{4(n_1 + n_2 - 2) - 1}\bigr)$.

## 4. Introductory z-Tests, t-Tests, and Multiple-Testing Control

The **one-sample z-test** ($Z = (\bar{x} - \mu_0)/(\sigma/\sqrt{n})$) applies when $\sigma$ is known; the **one-sample t-test** ($T = (\bar{x} - \mu_0)/(s/\sqrt{n}), \nu = n - 1$) applies when $\sigma$ is unknown ($n \ge 2, s > 0$). When comparing two independent groups, **Welch's two-sample t-test** (Welch, 1947; R default `var.equal = FALSE`) avoids the fragile equal-variance assumption by scaling $\bar{x}_1 - \bar{x}_2$ by $\sqrt{s_1^2/n_1 + s_2^2/n_2}$ with approximate Satterthwaite degrees of freedom $\nu_W$.

When testing $m$ simultaneous hypotheses, unadjusted thresholds rapidly inflate false discoveries: under $m = 20$ independent true nulls at $\alpha = 0.05$, the **Family-Wise Error Rate (FWER)**—the probability of at least one false positive—reaches $1 - 0.95^{20} = 64.15\%$. **Bonferroni adjustment** ($p_i^{\mathrm{Bonf}} = \min(1, m p_i)$) guarantees strong FWER control under arbitrary dependence but sacrifices power as $m$ grows. The **Benjamini–Hochberg (BH, 1995) procedure** controls the **False Discovery Rate (FDR)**—the expected share of false rejections among all rejections—via step-up adjusted values $p^{\mathrm{BH}}_{(i)} = \min_{j \ge i}(\min(1, \frac{m}{j}p_{(j)}))$, retaining substantially greater power in exploratory and high-dimensional research.

## 5. Worked Reproducible Examples

| Case | Setup & Data | Test Statistic & df | Exact p-Values | Effect Size / Additional Output |
| :--- | :--- | :--- | :--- | :--- |
| 5A One-sample z-test | $\mu_0=500, \sigma=12, n=36, \bar{x}=504.8$ | $z = 2.4000$ | $p_{\text{two}} = 0.016395$; $p_{>} = 0.008198$ | Cohen's $d = 0.4000$ |
| 5B One-sample t-test | Thermal resistance ($n=10, \mu_0=40.0$, $\bar{x}=41.9, s=0.8731$) | $t = 6.8820$, $\nu = 9$ | $p_{\text{two}} = 7.211\times 10^{-5}$; $p_{>} = 3.605\times 10^{-5}$ | $d = 2.1763$; 95% CI `(41.2755, 42.5245)` |
| 5C Welch two-sample t | Cooling time A ($\bar{x}=33.50$) vs. B ($\bar{x}=30.50$), $n_1=n_2=8$ | $T_W = 5.5846$, $\nu_W = 13.988$ | $p_{\text{two}} = 6.750\times 10^{-5}$ | $d = 2.7923$; Hedges' $g = 2.6400$ |
| 5E Practical vs. Stat Sig | $\delta = 0.2, \sigma = 12.0, n = 25{,}000$ | $z = 2.6352$ | $p_{\text{two}} = 0.008408$ | $d = 0.0167$ (statistically small $p$, tiny effect) |
| 5F Multiplicity ($m=5$) | Raw $p = [0.004, 0.018, 0.039, 0.140, 0.620]$ | — | Bonf: `[0.020, 0.090, 0.195, 0.700, 1.000]` | BH-FDR: `[0.020, 0.045, 0.065, 0.175, 0.620]` |
