# Probability Distributions (`statistics.probability.distributions`, v0.1.0)

## 1. Random Variables, Support, PMF, PDF, and CDF

Whereas descriptive statistics summarizes observed data, **probability theory** specifies the forward mathematical model describing how random outcomes arise. A **random variable** $X : \Omega \to \mathbb{R}$ is a measurable function assigning a real number to each outcome $\omega$ in a sample space $\Omega$, and its **support** $\mathcal{S}_X$ is the set of values carrying probability.

**Discrete random variables** assume values in a finite or countably infinite set $\mathcal{S}_X$ governed by a **Probability Mass Function (PMF)** $p_X(x) = P(X = x) \ge 0$ normalized so that $\sum_{x \in \mathcal{S}_X} p_X(x) = 1$. **Continuous random variables** assume values over real intervals governed by a **Probability Density Function (PDF)** $f_X(x) \ge 0$ normalized so that $\int_{-\infty}^{\infty} f_X(x)\,dx = 1$, where probabilities equal integrated areas: $P(a \le X \le b) = \int_a^b f_X(x)\,dx$. Crucially, $f_X(x)$ is a *density* (probability per unit of $X$), **not** a probability: it can exceed 1 (for example, $\mathrm{Uniform}(0, 0.2)$ has $f(x) = 5$), and at any single point $P(X = x) = 0$. Both discrete and continuous laws share the **Cumulative Distribution Function (CDF)** $F_X(x) = P(X \le x)$, which is non-decreasing, right-continuous, spans from 0 at $-\infty$ to 1 at $+\infty$, and yields interval probabilities via $P(a < X \le b) = F_X(b) - F_X(a)$.

## 2. Expected Value and Variance

Assuming absolute convergence ($\sum |x|p_X(x) < \infty$ or $\int |x|f_X(x)\,dx < \infty$), the **expected value** (theoretical mean) and **variance** are:
$$\mu = E[X] = \begin{cases} \sum_{x \in \mathcal{S}_X} x\,p_X(x) & \text{(discrete)}, \\ \int_{-\infty}^{\infty} x\,f_X(x)\,dx & \text{(continuous)}, \end{cases} \qquad \sigma^2 = \operatorname{Var}(X) = E[(X - \mu)^2] = E[X^2] - (E[X])^2.$$
Expected value is linear unconditionally ($E[aX + b] = aE[X] + b$, $E[X + Y] = E[X] + E[Y]$), whereas variance scales quadratically and ignores location shifts ($\operatorname{Var}(aX + b) = a^2\operatorname{Var}(X)$). For independent random variables $X$ and $Y$, variances add: $\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y)$.

## 3. Canonical Introductory Probability Distributions

| Distribution | Parameters & Domain | Support $\mathcal{S}_X$ | PMF / PDF | Mean $E[X]$ | Variance $\operatorname{Var}(X)$ | Key Conditions & Limitations |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Bernoulli**($p$) | $p \in [0, 1]$ | $\{0, 1\}$ | $p^k(1-p)^{1-k}$ | $p$ | $p(1-p)$ | Single binary trial; degenerate point mass when $p \in \{0, 1\}$. |
| **Binomial**($n, p$) | $n \in \mathbb{Z}_{\ge 0}$, $p \in [0, 1]$ | $\{0, 1, \dots, n\}$ | $\binom{n}{k}p^k(1-p)^{n-k}$ | $np$ | $np(1-p)$ | Fixed $n$, independent trials, constant $p$; breaks under sampling without replacement from small populations or varying $p$. |
| **Poisson**($\lambda$) | $\lambda > 0$ | $\{0, 1, 2, \dots\}$ | $\lambda^k e^{-\lambda}/k!$ | $\lambda$ | $\lambda$ | Independent rare events at constant rate; requires mean $=$ variance (fails under overdispersed or clustered counts). |
| **Uniform**($a, b$) | $-\infty < a < b < \infty$ | $[a, b]$ | $\frac{1}{b-a}$ | $\frac{a+b}{2}$ | $\frac{(b-a)^2}{12}$ | Constant density on finite interval; discontinuous endpoints; unsuitable for centrally clustered data. |
| **Normal**($\mu, \sigma^2$) | $\mu \in \mathbb{R}$, $\sigma > 0$ | $(-\infty, \infty)$ | $\frac{1}{\sigma\sqrt{2\pi}}e^{-\frac{(x-\mu)^2}{2\sigma^2}}$ | $\mu$ | $\sigma^2$ | Symmetric light-tailed bell curve; unbounded support can assign nonzero probability to negative values for positive physical quantities; poor fit for skewed or heavy-tailed data. |
| **Standard Normal** | $\mu = 0, \sigma = 1$ | $(-\infty, \infty)$ | $\phi(z) = \frac{1}{\sqrt{2\pi}}e^{-z^2/2}$ | $0$ | $1$ | Reference law via $Z = (X - \mu)/\sigma$; CDF $\Phi(z)$ lacks elementary closed form and is computed numerically via `erfc`. |

Standardization $Z = (X - \mu)/\sigma$ maps any Normal($\mu, \sigma^2$) random variable onto $\mathcal{N}(0, 1)$ so $P(X \le x) = \Phi((x-\mu)/\sigma)$. Roughly 68.27% of probability mass falls within $\mu \pm 1\sigma$, 95.45% within $\mu \pm 2\sigma$, and 99.73% within $\mu \pm 3\sigma$.

## 4. Worked Neutral Scientific Examples

All probabilities and moments below were checked against exact `Fraction`, 50-digit `Decimal`, and composite Simpson quadrature:

| Scientific Scenario | Model & Parameters | Theoretical Moments | Key Computed Probabilities |
| :--- | :--- | :--- | :--- |
| Telemetry packet integrity | Bernoulli($p = 0.85$) | Mean 0.85, Var 0.1275, SD 0.3571 | $P(X=1)=0.85$, $P(X=0)=0.15$ |
| Seed germination assay | Binomial($n=12, p=0.25$) | Mean 3.0, Var 2.25, SD 1.5 | $P(X=3)=0.258104$, $P(X\le 3)=0.648779$, $P(X\ge 5)=0.157644$ |
| Background photon counts/min | Poisson($\lambda = 4.0$) | Mean 4.0, Var 4.0, SD 2.0 | $P(X=4)=0.195367$, $P(X\le 2)=0.238103$, $P(X\ge 7)=0.110674$ |
| Instrument quantization window | Uniform($a=2.0, b=10.0$) | Mean 6.0, Var 5.3333, SD 2.3094 | $f(5)=0.125$, $P(3\le X\le 7)=0.500000$ |
| Analytical balance mass readout | Normal($\mu=50.0\text{ g}, \sigma=4.0\text{ g}$) | Mean 50.0 g, Var 16.0 g², SD 4.0 g | $z(56)=1.5$, $P(X\le 56)=0.933193$, $P(46\le X\le 54)=0.682689$ |

To demonstrate the Poisson rare-event limit empirically, $\mathrm{Binomial}(n = 1000, p = 0.004)$ gives $P(X = 4) \approx 0.195759$, matching $\mathrm{Poisson}(\lambda = 4.0)$ (`0.195367`) within `3.92e-4`.

## 5. Common Misconceptions and Limitations

Four conceptual mistakes recur among beginners. First, density values $f(x) > 1$ do not violate probability axioms; probabilities are integrated areas over intervals, not point heights. Second, assuming every empirical measurement follows a Normal distribution leads to serious tail miscalibration on skewed or heavy-tailed measurements. Third, applying the Poisson model to clustered or overdispersed count data (where sample variance markedly exceeds the sample mean) understates extreme-count risk. Fourth, an empirical histogram is an estimate from finite data, not the true underlying probability law; distributional fit must always be evaluated with graphical and quantitative diagnostics.
