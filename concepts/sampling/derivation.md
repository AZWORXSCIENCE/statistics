# Mathematical Derivations: Sampling and Sampling Distributions (`statistics.inference.sampling`, v0.1.0)

## 1. Exact Mean and Standard Error Under i.i.d. Sampling (Exact Finite-n)

**Assumptions**: $X_1, \dots, X_n$ ($n \ge 1$) are pairwise uncorrelated random variables with common finite mean $\mu$ and common finite variance $\sigma^2 < \infty$; normality is not required.

**Derivation**: By linearity of expectation, $E[\bar{X}] = \frac{1}{n}\sum_{i=1}^n E[X_i] = \mu$. Because $\operatorname{Cov}(X_i, X_j) = 0$ for $i \ne j$,
$$\operatorname{Var}(\bar{X}) = \frac{1}{n^2}\sum_{i=1}^{n}\operatorname{Var}(X_i) = \frac{\sigma^2}{n} \implies \mathrm{SE}(\bar{X}) = \frac{\sigma}{\sqrt{n}}. \qquad \square$$

## 2. Finite Population Correction Under SRS Without Replacement (Exact Finite-N)

**Assumptions**: Simple random sample of size $n$ ($1 \le n \le N$) drawn **without replacement** from finite population $\{y_1, \dots, y_N\}$ ($N \ge 2$) with $\mu = \frac{1}{N}\sum y_k$ and $\sigma^2 = \frac{1}{N}\sum (y_k - \mu)^2$.

**Derivation**:
1. Marginally, each draw $X_i$ is uniform on $\{y_1, \dots, y_N\}$, giving $E[X_i] = \mu$ and $\operatorname{Var}(X_i) = \sigma^2$.
2. For $i \ne j$, since $0 = \left(\sum_{k=1}^N (y_k - \mu)\right)^2 = N\sigma^2 + \sum_{k \ne \ell}(y_k - \mu)(y_\ell - \mu)$, we obtain $\sum_{k \ne \ell}(y_k - \mu)(y_\ell - \mu) = -N\sigma^2$, hence:
   $$\operatorname{Cov}(X_i, X_j) = \frac{1}{N(N-1)}\sum_{k \ne \ell}(y_k - \mu)(y_\ell - \mu) = -\frac{\sigma^2}{N - 1}.$$
3. Summing $n$ variance terms and $n(n-1)$ covariance terms in $\operatorname{Var}(\bar{X})$ gives:
   $$\operatorname{Var}_{\mathrm{WOR}}(\bar{X}) = \frac{1}{n^2}\left[n\sigma^2 - n(n-1)\frac{\sigma^2}{N-1}\right] = \frac{\sigma^2}{n}\left(\frac{N - n}{N - 1}\right) \implies \mathrm{SE}_{\mathrm{WOR}}(\bar{X}) = \frac{\sigma}{\sqrt{n}}\sqrt{\frac{N - n}{N - 1}}. \qquad \square$$

## 3. Exact Variance Under Proportional Stratified SRS Without Replacement

With $H$ strata of sizes $N_h$, weights $W_h = N_h/N$, within-stratum variances $\sigma_h^2$, and independent SRS WOR sizes $n_h$, $\bar{X}_{\mathrm{st}} = \sum_{h=1}^H W_h \bar{X}_h$ has exact variance:
$$\operatorname{Var}(\bar{X}_{\mathrm{st}}) = \sum_{h=1}^{H} W_h^2 \frac{\sigma_h^2}{n_h}\left(\frac{N_h - n_h}{N_h - 1}\right),$$
completely removing between-stratum variance from estimation error. $\square$

## 4. Weak Law of Large Numbers (Chebyshev Bound) and CLT Sketch (Asymptotic)

**Weak LLN**: Applying Markov's inequality to $(\bar{X}_n - \mu)^2 \ge 0$ gives Chebyshev's bound for all $\varepsilon > 0$:
$$P(|\bar{X}_n - \mu| \ge \varepsilon) \le \frac{\operatorname{Var}(\bar{X}_n)}{\varepsilon^2} = \frac{\sigma^2}{n\varepsilon^2} \xrightarrow{n \to \infty} 0. \qquad \square$$

**CLT Sketch (Asymptotic)**: Let $Y_i = (X_i - \mu)/\sigma$ be i.i.d. with mean 0, variance 1, and finite MGF $M_Y(t) = 1 + \frac{1}{2}t^2 + o(t^2)$ near 0. Then $M_{Z_n}(t) = \bigl[M_Y(t/\sqrt{n})\bigr]^n = \bigl(1 + \frac{t^2}{2n} + o(1/n)\bigr)^n \to e^{t^2/2}$, the unique MGF of $\mathcal{N}(0, 1)$. (Replacing MGFs by characteristic functions extends the proof to all finite-variance laws.) Moreover, if the third central moment $\mu_3$ exists, exact cumulant additivity gives $\gamma_1(\bar{X}_n) = \gamma_1(X)/\sqrt{n}$. $\square$
