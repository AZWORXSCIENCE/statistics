# Descriptive Statistics (`statistics.descriptive.summary`, v0.1.0)

## 1. Foundations: Populations, Samples, and Data Taxonomy

Descriptive statistics comprises numerical summaries and graphical displays that organize, condense, and diagnose observed datasets before any inference to unobserved units is attempted. A **population** is the entire target collection of units or measurements of scientific interest (size $N$, finite or conceptually infinite), characterized by fixed numerical **parameters** such as population mean $\mu$ and population variance $\sigma^2$. A **sample** is an observed subset of $n$ units drawn from that population, summarized by observable **statistics** such as sample mean $\bar{x}$ and sample variance $s^2$.

Measured variables divide along two foundational axes. **Qualitative (categorical) variables** assign observations to named labels or classes (such as soil horizon or mineral family), which may be unordered (*nominal*) or ranked (*ordinal*). **Quantitative (numerical) variables** record magnitudes where arithmetic differences carry empirical meaning. Within quantitative data, **discrete data** take isolated countable values with gaps (such as defective items per batch or photon counts $0, 1, 2, \dots$), whereas **continuous data** can theoretically assume any value on a real interval (such as temperature, mass, or latency), constrained only by instrument precision.

S. S. Stevens (1946) classified measurement into four **levels of measurement** defined by the mathematical transformations that preserve empirical meaning:

| Measurement Level | Empirical Operations Preserved | Permissible Transformations | Appropriate Descriptive Summaries | Scientific Example |
| :--- | :--- | :--- | :--- | :--- |
| **Nominal** | Identity / classification ($=$ vs. $\ne$) | Any one-to-one relabeling | Counts, proportions, mode | Mineral species, sensor ID |
| **Ordinal** | Rank ordering ($<, =, >$) | Strictly increasing monotonic maps | Mode, median, percentiles, IQR (caution on gaps) | Mohs hardness, severity grade |
| **Interval** | Equality of differences; arbitrary zero | Positive affine maps $x' = ax + b$ ($a > 0$) | Mean, SD, variance, skewness (no ratios) | Temperature in °C, calendar year |
| **Ratio** | Equality of ratios; true physical zero | Positive scaling $x' = ax$ ($a > 0$) | All interval statistics plus geometric mean, CV | Mass (kg), Kelvin (K), latency (ms) |

## 2. Frequency Distributions, Histograms, and Box Plots

A **frequency distribution** partitions data into mutually exclusive classes or contiguous numerical intervals (bins) and tabulates raw counts $f_j$, relative frequencies $f_j / n$, and cumulative relative frequencies $\sum_{k \le j} f_k / n$. For grouped or continuous quantitative data, a **histogram** plots adjacent bars whose widths represent class intervals. Per NIST/SEMATECH Section 1.3.3.14, bar heights admit three normalizations: raw counts ($f_j$), relative frequencies ($f_j / n$, summing to 1), or **probability density** ($f_j / (n \cdot w_j)$, where $w_j$ is bin width so total bar area equals 1, enabling direct overlay of a continuous probability density curve). Bin width strongly governs visual interpretation; while Sturges' rule ($k \approx 1 + \log_2 n$) tends to oversmooth large or skewed datasets, the **Freedman–Diaconis rule** chooses bin width $h = 2 \cdot \mathrm{IQR} \cdot n^{-1/3}$, balancing $L_2$ density accuracy against outlier resistance.

A **box plot** (Tukey, 1977; NIST Section 1.3.3.7) condenses a univariate distribution into its five-number summary ($\min, Q_1, \text{median}, Q_3, \max$) together with explicit exploratory outlier fences. The central box extends from the first quartile $Q_1$ (25th percentile) to the third quartile $Q_3$ (75th percentile), spanning the central 50% of observations, with an internal mark at the median $Q_2$. **Tukey inner fences** sit at $L_1 = Q_1 - 1.5 \cdot \mathrm{IQR}$ and $U_1 = Q_3 + 1.5 \cdot \mathrm{IQR}$ (with outer fences at $\pm 3.0 \cdot \mathrm{IQR}$). Whiskers extend to the most extreme observed values inside $[L_1, U_1]$, while observations outside $[L_1, U_1]$ are flagged as **exploratory outliers**.

## 3. Measures of Location, Dispersion, Percentiles, and Quartiles

Three complementary statistics summarize central location. The **arithmetic mean** ($\mu = \frac{1}{N}\sum_{i=1}^N x_i$ for a population; $\bar{x} = \frac{1}{n}\sum_{i=1}^n x_i$ for a sample) acts as the physical center of mass, uses every observation, and satisfies $\sum_{i=1}^n (x_i - \bar{x}) = 0$, yet is sensitive to extreme values. The **median** ($\tilde{x}$ or $Q_2$) is the middle order statistic $x_{((n+1)/2)}$ for odd $n$ or $\frac{1}{2}(x_{(n/2)} + x_{(n/2 + 1)})$ for even $n$, achieving a 50% breakdown point against outliers. The **mode** identifies the most frequent value(s); datasets may be unimodal, multimodal, or have no repeated mode when all measurements are unique, and the mode is the only location measure valid for nominal data.

Spread (dispersion) measures quantify how tightly observations cluster around center. The **range** $R = x_{(n)} - x_{(1)}$ is transparent but depends entirely on the two extreme values and grows with sample size $n$. **Percentiles and quartiles** partition sorted observations by cumulative proportion $p \in [0, 1]$. Because finite discrete samples admit multiple interpolation rules, Hyndman and Fan (1996) cataloged nine canonical quantile estimators (Types 1–9). Following R and NumPy defaults, this concept uses **Type 7**: let $h = (n - 1)p$, $j = \lfloor h \rfloor$, and $g = h - j$; then $Q(p) = (1 - g)x_{(j+1)} + g x_{(j+2)}$ (1-based order statistics). Quartiles are $Q_1 = Q(0.25)$, $Q_2 = Q(0.50)$, $Q_3 = Q(0.75)$, and the **Interquartile Range** $\mathrm{IQR} = Q_3 - Q_1$ measures central spread robustly.

The **population variance** ($\sigma^2$) and **sample variance** ($s^2$) measure average squared deviation from the mean, while their square roots ($\sigma = \sqrt{\sigma^2}$, $s = \sqrt{s^2}$) restore the original measurement units:
$$\sigma^2 = \frac{1}{N}\sum_{i=1}^{N}(x_i - \mu)^2, \qquad s^2 = \frac{1}{n - 1}\sum_{i=1}^{n}(x_i - \bar{x})^2.$$
**Why Sample Variance Divides by $n - 1$ (Bessel's Correction)**: When $\mu$ is unknown and replaced by $\bar{x}$, the sample mean uniquely minimizes $\sum_{i=1}^n (x_i - c)^2$ over all constants $c \in \mathbb{R}$, obeying the exact identity $\sum (x_i - \mu)^2 = \sum (x_i - \bar{x})^2 + n(\bar{x} - \mu)^2$. Consequently, $\sum (x_i - \bar{x})^2$ systematically underestimates $\sum (x_i - \mu)^2$, reflecting the loss of **1 degree of freedom** imposed by the linear constraint $\sum (x_i - \bar{x}) = 0$. Dividing by $n$ yields an average underestimation factor of $(n - 1)/n$, whereas dividing by $n - 1$ restores exact unbiasedness: $E[s^2] = \sigma^2$ under i.i.d. finite-variance sampling. By Jensen's inequality, however, $s = \sqrt{s^2}$ retains a slight downward bias ($E[s] < \sigma$) that vanishes asymptotically as $n \to \infty$.

## 4. Skewness and Exploratory Outliers

**Skewness** quantifies distributional asymmetry. NIST Section 1.3.5.11 defines moment skewness $g_1$ using $n$ in the denominator of both the third central moment $m_3$ and second central moment $m_2$, while the **adjusted Fisher–Pearson sample skewness** $G_1$ applies a finite-sample adjustment for $n \ge 3$:
$$g_1 = \frac{\frac{1}{n}\sum_{i=1}^n (x_i - \bar{x})^3}{\left[\frac{1}{n}\sum_{i=1}^n (x_i - \bar{x})^2\right]^{3/2}}, \qquad G_1 = \frac{\sqrt{n(n-1)}}{n-2} g_1 \quad (n \ge 3).$$
Symmetric distributions have zero skewness; **right-skewed** (positively skewed) data exhibit an extended upper tail ($g_1 > 0$), whereas **left-skewed** (negatively skewed) data exhibit an extended lower tail ($g_1 < 0$). An **outlier** is a point lying unusually far from the bulk of the data. Flagging a value beyond Tukey's $1.5 \cdot \mathrm{IQR}$ fences is strictly an *exploratory signal*, never automatic grounds for deletion: even exact normal samples flag roughly 0.70% of observations (about 1 in 140) outside $1.5 \cdot \mathrm{IQR}$. Analysts must investigate whether a flagged point reflects instrument error, logging corruption, or genuine physical variation.

## 5. Worked Examples (Synthetic Laboratory Datasets)

Two independently constructed laboratory datasets and a symmetric control dataset illustrate location, dispersion, Bessel's correction, and outlier sensitivity:

| Summary Metric | Dataset 1A: Seedling Heights (cm, $n=10$) | Dataset 1B: Sensor Latency (ms, $n=11$) | Dataset 1C: Symmetric Offsets ($n=5$) |
| :--- | :---: | :---: | :---: |
| Raw Values | `[12, 14, 14, 15, 16, 17, 18, 19, 20, 25]` | `[10, 11, 12, 12, 13, 14, 15, 16, 17, 18, 42]` | `[2, 4, 6, 8, 10]` |
| Mean ($\bar{x}$) | 17.000 cm (exact 17) | 16.364 ms (exact 180/11) | 6.000 (exact 6) |
| Median ($Q_2$) / Mode | 16.500 cm / 14.0 cm | 14.000 ms / 12.0 ms | 6.000 / none |
| Population Var ($\sigma^2$) / SD ($\sigma$) | 12.600 cm² / 3.550 cm | 71.504 ms² / 8.456 ms | 8.000 / 2.828 |
| Sample Var ($s^2$) / SD ($s$) | 14.000 cm² / 3.742 cm | 78.655 ms² / 8.869 ms | 10.000 / 3.162 |
| Type-7 $Q_1, Q_3$, IQR | 14.25, 18.75, 4.50 cm | 12.00, 16.50, 4.50 ms | 4.00, 8.00, 4.00 |
| Tukey Fences / Outliers | `[7.5, 25.5]` cm / none | `[5.25, 23.25]` ms / `[42.0]` ms | `[-2.0, 14.0]` / none |
| Skewness $g_1$ / Adjusted $G_1$ | 0.805 / 0.955 | 2.439 / 2.842 | 0.000 / 0.000 |

Comparing Dataset 1A and Dataset 1B highlights robustness directly: introducing a single anomalous reading of 42.0 ms pulls $\bar{x}$ well above the median (16.364 ms vs. 14.000 ms) and inflates sample SD to 8.869 ms, while the IQR stays completely stable at 4.50 ms and the upper Tukey fence (23.25 ms) isolates 42.0 ms immediately.

## 6. Common Misconceptions and Methodological Limitations

Descriptive summaries are frequently misapplied when distribution shape or measurement scale is ignored. First, treating the mean and standard deviation as universal summaries fails on skewed or heavy-tailed data (such as Cauchy noise, where sample SD explodes); reporting median and IQR alongside graphical diagnostics prevents distortion. Second, box plots conceal **multimodality**, since a bimodal mixture can share identical quartiles with a symmetric bell curve; always inspect a histogram or dot plot as well. Third, as Anscombe (1973) demonstrated, structurally distinct datasets can share identical numerical summaries. Fourth, blindly discarding exploratory outliers biases scale estimates downward and suppresses genuine anomalies. Finally, averaging nominal codes or asserting that 20 °C is "twice as hot" as 10 °C violates Stevens' measurement-scale invariants.
