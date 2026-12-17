# Estimation and Confidence Intervals (`statistics.inference.estimation`, v0.1.0)

## 1. Point Estimators, Bias, Variance, MSE, and Consistency

In classical frequentist inference, an unknown population parameter $\theta$ (such as $\mu, \sigma^2$, or $p$) is a **fixed deterministic constant**, while a **point estimator** $\hat{\theta} = T(X_1, \dots, X_n)$ is a random variable whose realized value on observed data is a **point estimate**. Four criteria quantify estimator performance. First, **bias** is $\operatorname{Bias}(\hat{\theta}) = E[\hat{\theta}] - \theta$; an **unbiased** estimator satisfies $E[\hat{\theta}] = \theta$ for all $\theta$, though unbiasedness alone is insufficient because using a single observation $X_1$ is unbiased for $\mu$ while discarding $n - 1$ measurements. Second, **estimator variance** $\operatorname{Var}(\hat{\theta})$ and **standard error** $\mathrm{SE}(\hat{\theta}) = \sqrt{\operatorname{Var}(\hat{\theta})}$ measure estimation precision across repeated samples. Crucially, estimator uncertainty ($\mathrm{SE}(\bar{X}) = \sigma/\sqrt{n}$) is distinct from individual observation variability ($\sigma$): $\bar{x} \pm s$ describes individual spread, whereas $\bar{x} \pm \widehat{\mathrm{SE}}$ (or a confidence interval) quantifies uncertainty about $\mu$.

Third, **Mean Squared Error (MSE)** combines variance and squared bias in an exact bias–variance decomposition:
$$\mathrm{MSE}(\hat{\theta}) = E[(\hat{\theta} - \theta)^2] = \operatorname{Var}(\hat{\theta}) + \left[\operatorname{Bias}(\hat{\theta})\right]^2.$$
A slightly biased estimator can achieve strictly smaller MSE than an unbiased alternative. For $n = 10$ i.i.d. draws from $\mathcal{N}(0, \sigma^2 = 4)$, the unbiased variance $s^2_{n-1}$ has exact $\mathrm{MSE} = 2\sigma^4/(n-1) = 32/9 \approx 3.5556$, whereas the biased divisor-$n$ MLE $s^2_n$ trades $\operatorname{Bias} = -0.4$ ($\operatorname{Bias}^2 = 0.16$) for lower variance (`2.88`), achieving smaller total $\mathrm{MSE} = 3.0400$ (corroborated across 5,000 draws: `3.5274` vs. `3.0297`). Fourth, **consistency** requires $\hat{\theta}_n \xrightarrow{P} \theta$ as $n \to \infty$, which holds whenever $\lim_{n\to\infty}\mathrm{MSE}(\hat{\theta}_n) = 0$.

## 2. Student's t-Distribution and Moment Existence Conditions

When estimating $\mu$ from a normal sample with unknown $\sigma$, substituting the random sample standard deviation $S$ yields $T = \frac{\bar{X} - \mu}{S/\sqrt{n}}$, which follows **Student's t-distribution** with $\nu = n - 1$ degrees of freedom (Student / William Sealy Gosset, 1908):
$$f_T(t; \nu) = \frac{\left(1 + t^2/\nu\right)^{-(\nu+1)/2}}{B(0.5, 0.5\nu)\sqrt{\nu}} \qquad (-\infty < t < \infty,\; \nu > 0).$$
Because $S$ introduces extra sampling variability, Student's t has heavier tails than $\mathcal{N}(0, 1)$, widening confidence intervals—especially for small $\nu$. Per NIST Section 1.3.6.6.4, $\nu = 1$ yields the **Cauchy distribution** (mean and variance undefined); mean $= 0$ exists for $\nu > 1$; variance $= \nu/(\nu - 2)$ exists for $\nu > 2$; skewness $= 0$ exists for $\nu > 3$; kurtosis $= 3(\nu - 2)/(\nu - 4)$ exists for $\nu > 4$; and as $\nu \to \infty$, $t_\nu \xrightarrow{d} \mathcal{N}(0, 1)$ ($t_{0.975, 11} = 2.201$, $t_{0.975, 100} = 1.984$, $z_{0.975} = 1.960$).

## 3. Interval Estimators for a Mean and a Proportion

An **interval estimator** $[L(X), U(X)]$ at confidence level $1 - \alpha \in (0, 1)$ brackets plausible parameter values. For a **population mean**, when $\sigma$ is known, the $z$-interval is $\bar{x} \pm z_{1-\alpha/2}\frac{\sigma}{\sqrt{n}}$ (exact for Normal parents; asymptotic via CLT otherwise); when $\sigma$ is unknown ($n \ge 2$), the Student's t-interval is $\bar{x} \pm t_{1-\alpha/2,\,n-1}\frac{s}{\sqrt{n}}$ (exact for Normal parents; asymptotically valid under finite variance).

For a **population proportion $p$** observed from $k$ successes in $n$ independent Bernoulli trials ($\hat{p} = k/n$), the introductory **Wald interval** $\hat{p} \pm z_{1-\alpha/2}\sqrt{\hat{p}(1-\hat{p})/n}$ suffers erratic under-coverage for small $n$ or extreme $p$ and collapses to zero width whenever $k = 0$ or $k = n$. The **Wilson score interval** (Wilson, 1927; Agresti & Coull, 1998; NIST Section 7.2.4.1) inverts the score test using the true variance $p(1-p)/n$:
$$\frac{\hat{p} + \frac{z^2}{2n} \pm z\sqrt{\frac{\hat{p}(1-\hat{p})}{n} + \frac{z^2}{4n^2}}}{1 + \frac{z^2}{n}}, \qquad z = z_{1-\alpha/2}.$$
The Wilson interval always lies inside $[0, 1]$, shifts its midpoint gently toward 0.5, remains informative at $k \in \{0, n\}$, and maintains actual coverage close to nominal $1 - \alpha$ across nearly all $(n, p)$. Interval width grows with higher confidence level $1 - \alpha$, larger dispersion $\sigma$ or $s$, and smaller sample size $n$.

## 4. Frequentist Interpretation of Confidence Intervals

In Neyman's (1937) frequentist framework, the confidence level $1 - \alpha$ describes the **long-run coverage rate of the random interval-generating procedure**: if random samples were repeatedly drawn from the same population under valid model assumptions, approximately 95% of the resulting random intervals would cover the fixed unknown parameter $\theta$. Crucially, one must **never** interpret a single already calculated frequentist interval (such as `[6.50, 6.58]`) as having a *"95% probability of containing $\mu$"*: once calculated, both endpoints and $\mu$ are fixed numbers, so $\mu$ is either inside the interval or outside it. Probability statements directly about $\theta$ given observed data belong to Bayesian credible intervals, which require a prior distribution.

## 5. Worked Examples and Coverage Simulation

| Dataset / Scenario | Parameter & Method | Point Estimate & Uncertainty | Resulting Confidence Interval |
| :--- | :--- | :--- | :--- |
| 4A Soil pH ($n=12, \nu=11$) | Mean, 95% & 99% t-CI | $\bar{x}=6.54$, $s=0.0631$, $\widehat{\mathrm{SE}}=0.0182$ | 95%: `(6.4999, 6.5801)` ; 99%: `(6.4834, 6.5966)` |
| 4B Mass check ($\sigma=0.08$ g, $n=16$) | Mean, 95% z-CI | $\bar{x}=100.03$ g, $\mathrm{SE}=0.0200$ g | 95%: `(99.9908, 100.0692)` g |
| 4C Germination ($k=68, n=100$) | Proportion, 95% | $\hat{p}=0.68$, $\widehat{\mathrm{SE}}=0.0466$ | Wald: `(0.5886, 0.7714)` ; Wilson: `(0.5834, 0.7633)` |
| Boundary ($k=0, n=20$) | Proportion, 95% | $\hat{p}=0.00$, Wald $\widehat{\mathrm{SE}}=0$ | Wald: `(0.0000, 0.0000)` (collapsed) ; Wilson: `(0.0000, 0.1611)` |

Across 2,000 simulated random samples of size $n = 15$ from $\mathcal{N}(50, 6^2)$ (`seed = 20260704`), `1,915 / 2,000 = 95.75%` of random 95% Student's t confidence intervals covered true $\mu = 50.0$, directly demonstrating frequentist procedural coverage.
