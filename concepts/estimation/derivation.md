# Mathematical Derivations: Estimation and Confidence Intervals (`statistics.inference.estimation`, v0.1.0)

## 1. Bias–Variance Decomposition of Mean Squared Error (Exact Theorem)

**Assumptions**: Estimator $\hat{\theta}$ has finite second moment $E[\hat{\theta}^2] < \infty$, with $\mu_{\hat{\theta}} = E[\hat{\theta}]$ and $\operatorname{Bias}(\hat{\theta}) = \mu_{\hat{\theta}} - \theta$.

**Proof**: Adding and subtracting $\mu_{\hat{\theta}}$ inside $(\hat{\theta} - \theta)^2$ yields:
$$\mathrm{MSE}(\hat{\theta}) = E\bigl[\bigl((\hat{\theta} - \mu_{\hat{\theta}}) + (\mu_{\hat{\theta}} - \theta)\bigr)^2\bigr] = E[(\hat{\theta} - \mu_{\hat{\theta}})^2] + 2(\mu_{\hat{\theta}} - \theta)E[\hat{\theta} - \mu_{\hat{\theta}}] + (\mu_{\hat{\theta}} - \theta)^2.$$
Since $E[\hat{\theta} - \mu_{\hat{\theta}}] = 0$, the middle term vanishes identically, establishing $\mathrm{MSE}(\hat{\theta}) = \operatorname{Var}(\hat{\theta}) + \left[\operatorname{Bias}(\hat{\theta})\right]^2$. $\square$

## 2. Pivotal Construction of the Student's t Confidence Interval (Exact Under Normality)

**Assumptions**: $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu, \sigma^2)$ with $n \ge 2$ and unknown $\sigma > 0$.

**Derivation**:
1. Under normality, $Z = \frac{\bar{X} - \mu}{\sigma/\sqrt{n}} \sim \mathcal{N}(0, 1)$, and by Cochran's theorem (Student, 1908; Casella & Berger Ch. 5), $V = (n - 1)S^2/\sigma^2 \sim \chi^2_{n-1}$ independently of $\bar{X}$.
2. Forming the ratio $T = \frac{Z}{\sqrt{V/(n-1)}} = \frac{\bar{X} - \mu}{S/\sqrt{n}} \sim t_{n-1}$ cancels the nuisance parameter $\sigma$, producing an exact pivotal quantity.
3. Let $t^* = t_{1-\alpha/2,\,n-1}$ satisfy $P(-t^* \le T \le t^*) = 1 - \alpha$. Isolating $\mu$ gives the exact coverage identity:
   $$1 - \alpha = P\!\left(\bar{X} - t^*\frac{S}{\sqrt{n}} \le \mu \le \bar{X} + t^*\frac{S}{\sqrt{n}}\right).$$
*(Exact for all $n \ge 2$ when parent data are Normal; asymptotically valid for non-normal finite-variance parents via CLT + Slutsky's theorem as $S \xrightarrow{P} \sigma$.)* $\square$

## 3. Quadratic Inversion for the Wilson Score Proportion Interval (Asymptotic Pivot)

**Assumptions**: $K \sim \mathrm{Binomial}(n, p)$, $\hat{p} = K/n$, using the asymptotic normal score pivot $(\hat{p} - p)/\sqrt{p(1-p)/n} \approx \mathcal{N}(0, 1)$.

**Derivation**: Squaring $|\hat{p} - p| \le z\sqrt{p(1-p)/n}$ ($z = z_{1-\alpha/2}$) yields the quadratic inequality $\left(1 + \frac{z^2}{n}\right)p^2 - \left(2\hat{p} + \frac{z^2}{n}\right)p + \hat{p}^2 \le 0$. Its discriminant simplifies to $\frac{4z^2}{n}\bigl(\hat{p}(1-\hat{p}) + \frac{z^2}{4n}\bigr)$, yielding the Wilson bounds:
$$p_{L, U} = \frac{\hat{p} + \frac{z^2}{2n} \pm z\sqrt{\frac{\hat{p}(1-\hat{p})}{n} + \frac{z^2}{4n^2}}}{1 + \frac{z^2}{n}}. \qquad \square$$
