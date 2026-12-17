# Sampling and Sampling Distributions (`statistics.inference.sampling`, v0.1.0)

## 1. Population Parameters, Sample Statistics, and Probability Sampling Designs

Statistical inference reasons backward from an observed sample to an unobserved population. A **population parameter** ($\mu, \sigma^2, p$) is an unknown fixed constant describing the full target population, whereas a **sample statistic** ($\bar{X}, S^2, \hat{P}$) is a function of a random sample and is therefore a **random variable** prior to observation. Objective inference rests on **probability (random) sampling**, in which every unit in the sampling frame receives a known, strictly positive probability of selection:

| Sampling Design | Selection Mechanism | Precision and Variance Profile | Primary Operational Hazard |
| :--- | :--- | :--- | :--- |
| **Simple Random Sampling (SRS)** | Every subset of size $n$ has equal inclusion probability (with or without replacement). | Baseline variance $\sigma^2/n$, or multiplied by FPC $(N-n)/(N-1)$ without replacement. | Requires a complete sampling frame; random chance can under-sample small strata. |
| **Stratified Sampling** | Partition population into $H$ non-overlapping homogeneous strata; draw independent SRS within each stratum (e.g., proportional $n_h \propto N_h$). | **Reduces variance sharply** when strata differ markedly in mean while being homogeneous internally. | Requires accurate auxiliary stratification labels prior to sampling. |
| **Systematic Sampling** | Draw a random starting offset in $[0, k)$ and select every $k$-th listed unit ($k = N/n$). | Simple field execution; spreads coverage evenly across ordered frames. | Severe bias if frame ordering has hidden **periodicity** aligned with step $k$. |
| **Cluster Sampling** | Partition population into intact groups (clusters), randomly sample clusters, and observe units inside chosen clusters. | Lowers field cost, but **inflates variance** when units inside a cluster resemble one another. | Treating $n$ clustered observations as $n$ independent SRS draws drastically understates SE. |

## 2. Sampling Bias, Selection Bias, and Sampling Variability

**Sampling variability** is the unavoidable random fluctuation of a statistic from one probability sample to another; it shrinks steadily as sample size $n$ grows. **Sampling bias** and **selection bias** are systematic distortions arising when the collection protocol systematically favors or omits subpopulations—through convenience sampling, frame undercoverage, or nonresponse. Crucially, **increasing sample size $n$ reduces random variability but does not repair selection bias**: a huge biased sample merely concentrates tightly around an incorrect target value.

## 3. Distribution of Individual Observations vs. Sampling Distribution

Understanding statistical inference requires separating two fundamentally different distributions. First, the **distribution of individual observations** describes how single population units $X_i$ vary around $\mu$, with spread quantified by the population standard deviation $\sigma$; this spread is a fixed property of the population and does **not** shrink as sample size $n$ increases. Second, the **sampling distribution of a statistic** (such as $\bar{X}$) is the theoretical distribution of values produced by repeatedly drawing samples of size $n$ under the same design. Its standard deviation—the **Standard Error (SE)**—measures estimator uncertainty and shrinks at rate $1/\sqrt{n}$:
$$\mathrm{SE}(\bar{X}) = \frac{\sigma}{\sqrt{n}} \quad \text{(i.i.d. / with replacement)}, \qquad \mathrm{SE}_{\mathrm{WOR}}(\bar{X}) = \frac{\sigma}{\sqrt{n}}\sqrt{\frac{N - n}{N - 1}} \quad \text{(SRS without replacement)}.$$
Because SE shrinks as $1/\sqrt{n}$, halving estimator uncertainty requires quadrupling $n$. When the sampling fraction $n/N \le 0.05$, the finite population correction (FPC) $\sqrt{(N-n)/(N-1)} \ge 0.975$ is negligible; at a full census ($n = N$), $\mathrm{FPC} = 0$ and $\mathrm{SE}_{\mathrm{WOR}} = 0$.

## 4. Law of Large Numbers (LLN) and Central Limit Theorem (CLT)

Two limit theorems govern the behavior of sample averages as $n$ grows. Under the **Law of Large Numbers (LLN)**, for i.i.d. random variables $X_1, X_2, \dots$ with finite mean $\mu$, the sample mean converges to $\mu$: the Weak LLN guarantees convergence in probability ($\bar{X}_n \xrightarrow{P} \mu$), and the Strong LLN guarantees almost-sure convergence ($P(\lim_{n\to\infty}\bar{X}_n = \mu) = 1$). Under the **Lindeberg–Lévy Central Limit Theorem (CLT)**, if additionally $0 < \sigma^2 < \infty$, the standardized sample mean converges in distribution to the Standard Normal law regardless of the parent population's shape:
$$Z_n = \frac{\bar{X}_n - \mu}{\sigma / \sqrt{n}} \xrightarrow{d} \mathcal{N}(0, 1) \quad \text{as } n \to \infty.$$
The exact-versus-asymptotic distinction is vital: when the parent population is already Normal($\mu, \sigma^2$), $\bar{X}_n \sim \mathcal{N}(\mu, \sigma^2/n)$ is **exact for every $n \ge 1$**; when the parent is skewed or non-normal, the CLT provides an **asymptotic approximation** whose accuracy improves as sample-mean skewness decays at rate $\gamma_1 / \sqrt{n}$.

## 5. Worked Reproducible Demonstrations (Observed Parameters vs. Simulated Sampling)

On the deterministic synthetic **120-plot ecological grid** (`seed = 20260703`), three 40-plot elevation strata—Lowland ($\mu_1 = 19.680, \sigma_1 = 3.325$), Midland ($\mu_2 = 35.254, \sigma_2 = 2.746$), and Highland ($\mu_3 = 50.334, \sigma_3 = 4.400$)—form a finite population with exact parameters $\mu = 35.0892$ and $\sigma = 13.0105$. For $n = 24$ sampled without replacement, exact analytical SE is 2.3853 under SRS versus 0.6577 under proportional stratified sampling ($n_h = 8$ per stratum), a 72.4% reduction confirmed across 2,000 Monte Carlo draws (`2.3604` vs. `0.6604`). Single illustrative draws (`seed = 101`) yield 33.7329 (SRS), 35.8958 (Stratified), 35.1046 (Systematic), and 38.7307 (3 clusters of 10 plots), whereas a **selection-biased convenience draw** restricted to Lowland plots yields 20.0275 (bias −15.0617).

On a strongly right-skewed **Exponential(rate = 0.5)** parent ($\mu = 2.0, \sigma = 2.0$, skewness $= 2.0$), a seeded LLN trajectory (`seed = 2026`) moves from 0.2537 ($n = 1$) to 1.5849 ($n = 10$), 2.1352 ($n = 100$), 1.9780 ($n = 1{,}000$), and 1.9629 ($n = 5{,}000$). Across 4,000 CLT replicates (`seed = 42`), increasing $n$ across 1, 4, 16, and 64 lowers empirical SE from 2.0556 → 0.9837 → 0.5033 → 0.2464 and dampens sample-mean skewness from 2.2159 → 0.9056 → 0.5401 → 0.2042, tracking the theoretical $2/\sqrt{n}$ law (`2.0, 1.0, 0.5, 0.25`).

## 6. Limitations of Sampling Assumptions

Standard sampling formulas break down under three common violations. First, heavy-tailed distributions with infinite variance—such as the Cauchy distribution ($t_1$)—lack finite moments, causing both LLN and CLT to fail. Second, correlated observations such as positively autocorrelated sensor time series or homogeneous clusters violate independence, making naive $\sigma/\sqrt{n}$ formulas systematically overconfident. Third, mechanical heuristics like "$n \ge 30$ guarantees normality" can fail badly for strongly skewed or multimodal populations, where tail probabilities may require much larger $n$.
