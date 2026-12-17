# Mathematical Derivations: Probability Distributions (`statistics.probability.distributions`, v0.1.0)

## 1. Variance Computational Identity and Affine Properties (Exact Theorems)

Assume $E[X^2] < \infty$ with $\mu = E[X]$. By linearity of expectation:
$$\operatorname{Var}(X) = E[(X - \mu)^2] = E[X^2 - 2\mu X + \mu^2] = E[X^2] - 2\mu E[X] + \mu^2 = E[X^2] - \mu^2.$$
For $Y = aX + b$ ($a, b \in \mathbb{R}$), $E[Y] = a\mu + b$, so $\operatorname{Var}(Y) = E[(aX + b - a\mu - b)^2] = a^2 E[(X-\mu)^2] = a^2\operatorname{Var}(X)$. $\square$

## 2. Bernoulli and Binomial Moments via Independent Indicators (Exact)

Let $B_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(p)$. Since $B_i^2 = B_i$ on $\{0, 1\}$, $E[B_i] = p$ and $\operatorname{Var}(B_i) = E[B_i^2] - p^2 = p(1 - p)$. For $X = \sum_{i=1}^n B_i \sim \mathrm{Binomial}(n, p)$, linearity of expectation and independence yield exact finite-$n$ moments:
$$E[X] = \sum_{i=1}^{n} E[B_i] = np, \qquad \operatorname{Var}(X) = \sum_{i=1}^{n} \operatorname{Var}(B_i) = np(1 - p). \qquad \square$$

## 3. Poisson Limit of the Binomial Distribution (Asymptotic) and Exact Moments

**Asymptotic Law of Rare Events**: Let $n \to \infty$ and $p_n \to 0$ with $np_n \to \lambda > 0$. For fixed integer $k \ge 0$,
$$\binom{n}{k} p_n^k (1 - p_n)^{n-k} = \frac{n(n-1)\cdots(n-k+1)}{n^k} \cdot \frac{(np_n)^k}{k!} \cdot \left(1 - \frac{np_n}{n}\right)^n (1 - p_n)^{-k} \xrightarrow{n \to \infty} \frac{\lambda^k e^{-\lambda}}{k!}. \qquad \square$$

**Exact Poisson Normalization and Moments**: Using $e^\lambda = \sum_{k=0}^\infty \lambda^k/k!$, $\sum_{k=0}^\infty \frac{\lambda^k e^{-\lambda}}{k!} = 1$. Shifting $j = k - 1$ gives $E[X] = \lambda e^{-\lambda}\sum_{j=0}^\infty \lambda^j/j! = \lambda$. Using the second factorial moment $E[X(X-1)] = \lambda^2 e^{-\lambda}\sum_{m=0}^\infty \lambda^m/m! = \lambda^2$, we obtain $E[X^2] = \lambda^2 + \lambda$ and hence $\operatorname{Var}(X) = (\lambda^2 + \lambda) - \lambda^2 = \lambda$. $\square$

## 4. Continuous Uniform Moments (Exact Calculus)

For $a < b$, $\int_a^b \frac{1}{b-a}\,dx = 1$, $E[X] = \frac{b^2 - a^2}{2(b-a)} = \frac{a+b}{2}$, and $E[X^2] = \frac{b^3 - a^3}{3(b-a)} = \frac{a^2 + ab + b^2}{3}$. Thus $\operatorname{Var}(X) = \frac{a^2 + ab + b^2}{3} - \frac{(a+b)^2}{4} = \frac{(b-a)^2}{12}$. $\square$

## 5. Gaussian Integral Normalization and Normal Standardization (Exact)

Let $I = \int_{-\infty}^{\infty} e^{-z^2/2}\,dz$. In polar coordinates ($x = r\cos\theta, y = r\sin\theta$),
$$I^2 = \int_0^{2\pi}\int_0^\infty r e^{-r^2/2}\,dr\,d\theta = 2\pi\bigl[-e^{-r^2/2}\bigr]_0^\infty = 2\pi \implies I = \sqrt{2\pi}.$$
Hence $\phi(z) = \frac{1}{\sqrt{2\pi}}e^{-z^2/2}$ integrates to 1. By odd symmetry of $z\phi(z)$, $E[Z] = 0$. Integrating by parts with $u = z$ and $dv = z\phi(z)\,dz$ ($v = -\phi(z)$) yields $\operatorname{Var}(Z) = \bigl[-z\phi(z)\bigr]_{-\infty}^\infty + \int_{-\infty}^{\infty}\phi(z)\,dz = 1$. Changing variables $X = \mu + \sigma Z$ ($\sigma > 0$) produces the general Normal PDF $f_X(x) = \frac{1}{\sigma}\phi((x-\mu)/\sigma)$ with $E[X] = \mu$ and $\operatorname{Var}(X) = \sigma^2$. Because $\Phi(z)$ lacks an elementary closed form, it is evaluated via the exact identity $\Phi(z) = \frac{1}{2}\operatorname{erfc}(-z/\sqrt{2})$. $\square$
