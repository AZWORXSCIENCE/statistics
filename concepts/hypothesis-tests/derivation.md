# Mathematical Derivations: Hypothesis Testing (`statistics.inference.hypothesis-tests`, v0.1.0)

## 1. Exact Duality Between Two-Sided t-Tests and Confidence Intervals (Exact Algebra)

For any sample of size $n \ge 2$ with $s > 0$ and critical value $t^* = t_{1-\alpha/2,\,n-1}$:
$$\text{Fail to reject } H_0:\mu = \mu_0 \iff \left|\frac{\bar{x} - \mu_0}{s/\sqrt{n}}\right| < t^* \iff \mu_0 \in \left(\bar{x} - t^*\frac{s}{\sqrt{n}},\; \bar{x} + t^*\frac{s}{\sqrt{n}}\right).$$
Thus $H_0$ is rejected at level $\alpha$ if and only if $\mu_0$ lies outside the $100(1-\alpha)\%$ two-sided t-interval. $\square$

## 2. Exact Analytical Power Function of the Two-Sided One-Sample z-Test (Exact Under Normality)

**Assumptions**: $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu, \sigma^2)$ with known $\sigma > 0$, testing $H_0: \mu = \mu_0$ vs. $H_a: \mu \ne \mu_0$ at level $\alpha$, with $z^* = z_{1-\alpha/2}$ and true shift $\delta = \mu - \mu_0$.

**Derivation**: Writing $Z = \frac{\bar{X} - \mu_0}{\sigma/\sqrt{n}} = Z_0 + \lambda_{\mathrm{ncp}}$ where $Z_0 \sim \mathcal{N}(0, 1)$ and $\lambda_{\mathrm{ncp}} = \frac{\delta}{\sigma/\sqrt{n}}$, we obtain:
$$\mathrm{Power}(\delta) = P(|Z| \ge z^* \mid \mu = \mu_0 + \delta) = \bigl[1 - \Phi(z^* - \lambda_{\mathrm{ncp}})\bigr] + \Phi(-z^* - \lambda_{\mathrm{ncp}}).$$
At $\delta = 0$, $\mathrm{Power}(0) = \alpha$; as $|\delta|\sqrt{n}/\sigma \to \infty$, $\mathrm{Power}(\delta) \to 1$. $\square$

## 3. Welch–Satterthwaite Effective Degrees of Freedom (Moment-Matching Approximation)

**Assumptions**: Independent normal samples $X_1, \dots, X_{n_1} \sim \mathcal{N}(\mu_1, \sigma_1^2)$ and $Y_1, \dots, Y_{n_2} \sim \mathcal{N}(\mu_2, \sigma_2^2)$ with possibly unequal variances. Let $V = \frac{S_1^2}{n_1} + \frac{S_2^2}{n_2}$ estimate $\tau^2 = \frac{\sigma_1^2}{n_1} + \frac{\sigma_2^2}{n_2}$. Matching the first two moments of $\frac{\nu_W V}{\tau^2}$ to $\chi^2_{\nu_W}$ (mean $\nu_W$, variance $2\nu_W$) using $\operatorname{Var}(V) = \frac{2(\sigma_1^2/n_1)^2}{n_1 - 1} + \frac{2(\sigma_2^2/n_2)^2}{n_2 - 1}$ and plugging in $s_1^2, s_2^2$ gives:
$$\hat{\nu}_W = \frac{\left(\frac{s_1^2}{n_1} + \frac{s_2^2}{n_2}\right)^2}{\frac{(s_1^2/n_1)^2}{n_1 - 1} + \frac{(s_2^2/n_2)^2}{n_2 - 1}}, \qquad \min(n_1 - 1, n_2 - 1) \le \hat{\nu}_W \le n_1 + n_2 - 2. \qquad \square$$

## 4. FWER Inflation and Bonferroni Bound (Exact Probability Bounds)

For $m$ true null events $E_i$ tested at level $\alpha$, independence yields $\mathrm{FWER} = 1 - (1 - \alpha)^m$. Without assuming independence, Boole's union bound guarantees:
$$\mathrm{FWER} = P\!\left(\bigcup_{i \in I_0} E_i\right) \le \sum_{i \in I_0} P(E_i) \le m \cdot \left(\frac{\alpha}{m}\right) = \alpha,$$
establishing strong FWER control for the Bonferroni rule $p_i^{\mathrm{Bonf}} = \min(1, m p_i) \le \alpha$. $\square$
