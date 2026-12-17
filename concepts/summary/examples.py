"""
AZWORXSCIENCE — Mission 07: Descriptive Statistics (statistics.descriptive.summary)
Version: 0.1.0 | License: NOASSERTION | Validation Level: L0

Deterministic, pure-standard-library Python implementation of core descriptive
statistics, Hyndman-Fan (1996) Type 7 quantiles, Tukey box plot summaries,
histograms, skewness (NIST moment g1 and adjusted Fisher-Pearson G1), and exact
enumeration verification of Bessel's (n - 1) correction.

Numerical Notes:
- Uses math.fsum for compensated summation in centered two-pass variance and
  third-moment calculations to reduce IEEE 754 cancellation error.
- Quantiles follow Hyndman & Fan (1996) Type 7 linear interpolation (R/NumPy default).
- When all data points are identical, histogram density is returned as None to
  avoid division by zero.
- No network access, no external dependencies, no personal data processing.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence


def _validate_numeric_sequence(
    data: Sequence[float],
    min_len: int = 1,
    name: str = "data",
) -> List[float]:
    """Validate that input is a non-empty sequence of finite real numbers."""
    if data is None or not isinstance(data, (list, tuple)):
        raise TypeError(f"{name} must be a list or tuple of finite real numbers.")
    if len(data) < min_len:
        raise ValueError(f"{name} requires at least {min_len} observation(s); got {len(data)}.")
    cleaned: List[float] = []
    for idx, val in enumerate(data):
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            raise TypeError(f"{name}[{idx}] must be a real number, not {type(val).__name__}.")
        fval = float(val)
        if not math.isfinite(fval):
            raise ValueError(f"{name}[{idx}] must be finite; got {val!r}.")
        cleaned.append(fval)
    return cleaned


def arithmetic_mean(data: Sequence[float]) -> float:
    """Compute arithmetic mean using compensated summation."""
    xs = _validate_numeric_sequence(data, min_len=1)
    return math.fsum(xs) / len(xs)


def median(data: Sequence[float]) -> float:
    """Compute the exact sample median."""
    xs = sorted(_validate_numeric_sequence(data, min_len=1))
    n = len(xs)
    mid = n // 2
    if n % 2 == 1:
        return xs[mid]
    return 0.5 * (xs[mid - 1] + xs[mid])


def modes(data: Sequence[float]) -> List[float]:
    """Return sorted mode(s); returns [] if every value occurs exactly once (n > 1)."""
    xs = _validate_numeric_sequence(data, min_len=1)
    counts: Dict[float, int] = {}
    for x in xs:
        counts[x] = counts.get(x, 0) + 1
    max_freq = max(counts.values())
    if max_freq == 1 and len(counts) > 1:
        return []
    return sorted(val for val, freq in counts.items() if freq == max_freq)


def quantile_type7(data: Sequence[float], p: float) -> float:
    """Compute sample quantile using Hyndman & Fan (1996) Type 7 interpolation."""
    xs = sorted(_validate_numeric_sequence(data, min_len=1))
    if isinstance(p, bool) or not isinstance(p, (int, float)) or not math.isfinite(float(p)):
        raise TypeError("p must be a finite real number.")
    fp = float(p)
    if fp < 0.0 or fp > 1.0:
        raise ValueError(f"Probability p must lie in [0, 1]; got {fp}.")
    n = len(xs)
    if n == 1:
        return xs[0]
    h = (n - 1) * fp
    lo = math.floor(h)
    hi = math.ceil(h)
    return xs[lo] + (h - lo) * (xs[hi] - xs[lo])


def variance(data: Sequence[float], ddof: int = 1) -> float:
    """Compute population (ddof=0) or Bessel-corrected sample (ddof=1) variance."""
    if isinstance(ddof, bool) or ddof not in (0, 1):
        raise ValueError("ddof must be 0 (population) or 1 (sample).")
    xs = _validate_numeric_sequence(data, min_len=1 + ddof)
    mu = arithmetic_mean(xs)
    ss = math.fsum((x - mu) ** 2 for x in xs)
    return ss / (len(xs) - ddof)


def std_dev(data: Sequence[float], ddof: int = 1) -> float:
    """Compute population (ddof=0) or sample (ddof=1) standard deviation."""
    return math.sqrt(variance(data, ddof=ddof))


def skewness_moment_g1(data: Sequence[float]) -> float:
    """Compute NIST 1.3.5.11 moment skewness g1 (using N in denominators)."""
    xs = _validate_numeric_sequence(data, min_len=2)
    n = len(xs)
    mu = arithmetic_mean(xs)
    m2 = math.fsum((x - mu) ** 2 for x in xs) / n
    if m2 == 0.0:
        raise ValueError("Skewness is undefined when variance is zero (constant data).")
    m3 = math.fsum((x - mu) ** 3 for x in xs) / n
    return m3 / (m2 ** 1.5)


def skewness_adjusted_G1(data: Sequence[float]) -> float:
    """Compute adjusted Fisher-Pearson sample skewness G1 (requires n >= 3)."""
    xs = _validate_numeric_sequence(data, min_len=3)
    n = len(xs)
    g1 = skewness_moment_g1(xs)
    return (math.sqrt(n * (n - 1)) / (n - 2)) * g1


def tukey_boxplot_summary(data: Sequence[float]) -> Dict[str, Any]:
    """Compute five-number summary, IQR, Tukey 1.5*IQR fences, whiskers, and outliers."""
    xs = sorted(_validate_numeric_sequence(data, min_len=1))
    q1 = quantile_type7(xs, 0.25)
    q2 = quantile_type7(xs, 0.50)
    q3 = quantile_type7(xs, 0.75)
    iqr = q3 - q1
    lower_fence = q1 - 1.5 * iqr
    upper_fence = q3 + 1.5 * iqr
    outliers = [x for x in xs if x < lower_fence or x > upper_fence]
    inliers = [x for x in xs if lower_fence <= x <= upper_fence]
    return {
        "min": xs[0],
        "q1": q1,
        "median": q2,
        "q3": q3,
        "max": xs[-1],
        "range": xs[-1] - xs[0],
        "iqr": iqr,
        "lower_fence": lower_fence,
        "upper_fence": upper_fence,
        "lower_whisker": inliers[0],
        "upper_whisker": inliers[-1],
        "outliers": outliers,
    }


def histogram_bins(data: Sequence[float], num_bins: int) -> List[Dict[str, Optional[float]]]:
    """Compute equal-width histogram bins with counts, relative frequencies, and density."""
    xs = _validate_numeric_sequence(data, min_len=1)
    if isinstance(num_bins, bool) or not isinstance(num_bins, int) or num_bins < 1:
        raise ValueError("num_bins must be a positive integer.")
    lo, hi = min(xs), max(xs)
    n = len(xs)
    if hi == lo:
        return [{"low": lo, "high": hi, "count": float(n), "relative_freq": 1.0, "density": None}]
    width = (hi - lo) / num_bins
    counts = [0] * num_bins
    for x in xs:
        idx = int((x - lo) / width)
        if idx >= num_bins:
            idx = num_bins - 1
        counts[idx] += 1
    return [
        {
            "low": lo + i * width,
            "high": lo + (i + 1) * width,
            "count": float(counts[i]),
            "relative_freq": counts[i] / n,
            "density": counts[i] / (n * width),
        }
        for i in range(num_bins)
    ]


def verify_bessel_exact_enumeration() -> Dict[str, Fraction]:
    """Demonstrate Bessel's correction exactly over all ordered n=2 WR samples from {2, 4, 10}."""
    pop = [Fraction(2), Fraction(4), Fraction(10)]
    mu = sum(pop) / len(pop)
    true_var = sum((x - mu) ** 2 for x in pop) / len(pop)
    samples = [(a, b) for a in pop for b in pop]
    exp_div_n = sum(((a - (a + b) / 2) ** 2 + (b - (a + b) / 2) ** 2) / 2 for a, b in samples) / len(samples)
    exp_div_n1 = sum(((a - (a + b) / 2) ** 2 + (b - (a + b) / 2) ** 2) for a, b in samples) / len(samples)
    return {
        "true_sigma2": true_var,
        "expected_uncorrected_div_n": exp_div_n,
        "expected_bessel_div_n_minus_1": exp_div_n1,
    }


def main() -> None:
    datasets = {
        "1A_Seedling_Heights_cm": [12.0, 14.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, 25.0],
        "1B_Sensor_Latency_ms": [10.0, 11.0, 12.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 42.0],
        "1C_Symmetric_Offsets": [2.0, 4.0, 6.0, 8.0, 10.0],
    }
    for name, vals in datasets.items():
        bp = tukey_boxplot_summary(vals)
        print(f"=== {name} (n={len(vals)}) ===")
        print(f"  Mean={arithmetic_mean(vals):.6f}, Median={median(vals):.6f}, Modes={modes(vals)}")
        print(f"  Pop Var={variance(vals, 0):.6f} (SD={std_dev(vals, 0):.6f})")
        print(f"  Samp Var={variance(vals, 1):.6f} (SD={std_dev(vals, 1):.6f})")
        print(f"  Q1={bp['q1']}, Q3={bp['q3']}, IQR={bp['iqr']}, Outliers={bp['outliers']}")
        print(f"  Skewness g1={skewness_moment_g1(vals):.6f}, G1={skewness_adjusted_G1(vals):.6f}")

    bessel = verify_bessel_exact_enumeration()
    print("=== Exact Enumeration Verification of Bessel's Correction (pop={2,4,10}, n=2 WR) ===")
    for k, v in bessel.items():
        print(f"  {k}: {v} ({float(v):.6f})")


if __name__ == "__main__":
    main()
