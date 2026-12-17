# Mathematical Derivations: Descriptive Statistics (`statistics.descriptive.summary`, v0.1.0)

## 1. Optimality of the Arithmetic Mean and Sum-of-Squares Decomposition (Exact Algebraic Theorem)

**Theorem 1 (Center-of-Mass / Parallel-Axis Identity)**: For any finite real observations $x_1, \dots, x_n$ ($n \ge 1$) with arithmetic mean $\bar{x} = \frac{1}{n}\sum_{i=1}^n x_i$, and any real constant $c \in \mathbb{R}$,
$$\sum_{i=1}^{n} (x_i - c)^2 = \sum_{i=1}^{n} (x_i - \bar{x})^2 + n(\bar{x} - c)^2.$$

**Assumptions**: Exact deterministic algebraic identity requiring only finite real numbers ($n \ge 1$).

**Proof**:
1. Add and subtract $\bar{x}$ inside the square:
   $$\sum_{i=1}^{n} (x_i - c)^2 = \sum_{i=1}^{n} \bigl[(x_i - \bar{x}) + (\bar{x} - c)\bigr]^2 = \sum_{i=1}^{n} (x_i - \bar{x})^2 + 2(\bar{x} - c)\sum_{i=1}^{n}(x_i - \bar{x}) + \sum_{i=1}^{n}(\bar{x} - c)^2.$$
2. By definition of $\bar{x}$, $\sum_{i=1}^{n}(x_i - \bar{x}) = \sum_{i=1}^{n} x_i - n\bar{x} = 0$, eliminating the cross-term identically.
3. Because $(\bar{x} - c)^2$ does not depend on $i$, $\sum_{i=1}^n (\bar{x} - c)^2 = n(\bar{x} - c)^2$. $\square$

Since $n(\bar{x} - c)^2 \ge 0$ with equality if and only if $c = \bar{x}$, the sample mean uniquely minimizes squared deviations. Setting $c = 0$ yields $\sum (x_i - \bar{x})^2 = \sum x_i^2 - n\bar{x}^2$, though in IEEE 754 floating-point code the centered two-pass sum with `math.fsum` is strongly preferred to avoid catastrophic cancellation.

## 2. Unbiasedness of Bessel-Corrected Sample Variance (Exact Finite-Sample Theorem)

**Theorem 2 (Bessel's Correction)**: Let $X_1, \dots, X_n$ ($n \ge 2$) be independent (or pairwise uncorrelated) identically distributed random variables with finite mean $E[X_i] = \mu$ and finite variance $\operatorname{Var}(X_i) = \sigma^2 < \infty$. For $\tilde{S}^2 = \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2$ and $S^2 = \frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2$,
$$E[\tilde{S}^2] = \frac{n - 1}{n}\sigma^2, \qquad E[S^2] = \sigma^2.$$

**Assumptions**: Exact finite-sample result requiring uncorrelated identically distributed observations with finite variance $\sigma^2 < \infty$; normality is **not** required.

**Proof**:
1. Apply Theorem 1 with $c = \mu$: $\sum_{i=1}^{n} (X_i - \bar{X})^2 = \sum_{i=1}^{n} (X_i - \mu)^2 - n(\bar{X} - \mu)^2$.
2. Apply linearity of expectation:
   $$E\!\left[\sum_{i=1}^{n}(X_i - \bar{X})^2\right] = \sum_{i=1}^{n} E[(X_i - \mu)^2] - n\,E[(\bar{X} - \mu)^2].$$
3. Since $E[(X_i - \mu)^2] = \sigma^2$ and $X_i$ are pairwise uncorrelated, $E[(\bar{X} - \mu)^2] = \operatorname{Var}(\bar{X}) = \frac{1}{n^2}\sum_{i=1}^n \sigma^2 = \frac{\sigma^2}{n}$.
4. Substituting yields $E\!\left[\sum_{i=1}^{n}(X_i - \bar{X})^2\right] = n\sigma^2 - n(\sigma^2/n) = (n - 1)\sigma^2$.
5. Dividing by $n$ gives $E[\tilde{S}^2] = \frac{n-1}{n}\sigma^2$ (downward bias $-\sigma^2/n$); dividing by $n - 1$ gives exact unbiasedness $E[S^2] = \sigma^2$. $\square$

## 3. Downward Bias of Sample Standard Deviation and Affine Transformation Laws (Exact)

**Theorem 3 (Jensen's Inequality for $S = \sqrt{S^2}$)**: Under Theorem 2 with $\operatorname{Var}(S) > 0$, $\operatorname{Var}(S) = E[S^2] - (E[S])^2 > 0$. Since $E[S^2] = \sigma^2$, $(E[S])^2 = \sigma^2 - \operatorname{Var}(S) < \sigma^2$, implying $E[S] < \sigma$. Asymptotically as $n \to \infty$, $\operatorname{Var}(S) \to 0$, so $S$ is asymptotically unbiased and consistent for $\sigma$. $\square$

For any affine rescaling $Y_i = aX_i + b$ ($a, b \in \mathbb{R}$), direct substitution yields exact equivariance/invariance relations: $\bar{y} = a\bar{x} + b$, $s_y^2 = a^2 s_x^2$, $s_y = |a|\,s_x$, and $g_1(Y) = \operatorname{sgn}(a)\,g_1(X)$ for $a \ne 0$.
