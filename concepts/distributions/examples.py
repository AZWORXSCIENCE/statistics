"""
AZWORXSCIENCE — Mission 07: Probability Distributions (statistics.probability.distributions)
Version: 0.1.0 | License: NOASSERTION | Validation Level: L0

Pure-standard-library Python implementations of Bernoulli, Binomial, Poisson,
Continuous Uniform, Normal, and Standard Normal PMFs, PDFs, CDFs, moments,
and standardization, with full parameter validation and log-space stability.

Numerical Notes:
- Binomial PMF uses exact math.comb for n <= 100 and log-gamma / log1p for n > 100.
- Poisson PMF uses log-space exp(k*log(lam) - lam - lgamma(k+1)) to prevent overflow.
- Normal CDF uses 0.5 * math.erfc(-z / sqrt(2)) for full tail precision.
- No external packages, no network access, no personal data.
"""

from __future__ import annotations

import math
from typing import Dict


def _check_finite(val: float, name: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise TypeError(f"{name} must be a real number, not {type(val).__name__}.")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"{name} must be finite; got {val!r}.")
    return fval


def _check_int(val: int, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise TypeError(f"{name} must be an integer, not {type(val).__name__}.")
    return val


def _check_prob(p: float, name: str = "p") -> float:
    fp = _check_finite(p, name)
    if fp < 0.0 or fp > 1.0:
        raise ValueError(f"{name} must lie in [0, 1]; got {fp}.")
    return fp


def bernoulli_pmf(k: int, p: float) -> float:
    fp = _check_prob(p)
    ik = _check_int(k, "k")
    if ik == 1:
        return fp
    if ik == 0:
        return 1.0 - fp
    return 0.0


def bernoulli_cdf(x: float, p: float) -> float:
    fp = _check_prob(p)
    fx = _check_finite(x, "x")
    if fx < 0.0:
        return 0.0
    if fx < 1.0:
        return 1.0 - fp
    return 1.0


def bernoulli_moments(p: float) -> Dict[str, float]:
    fp = _check_prob(p)
    var = fp * (1.0 - fp)
    return {"mean": fp, "variance": var, "std": math.sqrt(var)}


def binomial_pmf(k: int, n: int, p: float) -> float:
    in_ = _check_int(n, "n")
    if in_ < 0:
        raise ValueError(f"n must be a non-negative integer; got {in_}.")
    fp = _check_prob(p)
    ik = _check_int(k, "k")
    if ik < 0 or ik > in_:
        return 0.0
    if fp == 0.0:
        return 1.0 if ik == 0 else 0.0
    if fp == 1.0:
        return 1.0 if ik == in_ else 0.0
    if in_ <= 100:
        return math.comb(in_, ik) * (fp ** ik) * ((1.0 - fp) ** (in_ - ik))
    log_c = math.lgamma(in_ + 1) - math.lgamma(ik + 1) - math.lgamma(in_ - ik + 1)
    return math.exp(log_c + ik * math.log(fp) + (in_ - ik) * math.log1p(-fp))


def binomial_cdf(x: float, n: int, p: float) -> float:
    in_ = _check_int(n, "n")
    if in_ < 0:
        raise ValueError(f"n must be a non-negative integer; got {in_}.")
    fp = _check_prob(p)
    fx = _check_finite(x, "x")
    if fx < 0.0:
        return 0.0
    if fx >= in_:
        return 1.0
    k_max = math.floor(fx)
    return min(1.0, math.fsum(binomial_pmf(i, in_, fp) for i in range(k_max + 1)))


def binomial_moments(n: int, p: float) -> Dict[str, float]:
    in_ = _check_int(n, "n")
    if in_ < 0:
        raise ValueError(f"n must be a non-negative integer; got {in_}.")
    fp = _check_prob(p)
    var = in_ * fp * (1.0 - fp)
    return {"mean": in_ * fp, "variance": var, "std": math.sqrt(var)}


def poisson_pmf(k: int, lam: float) -> float:
    flam = _check_finite(lam, "lam")
    if flam <= 0.0:
        raise ValueError(f"lam must be strictly positive (> 0); got {flam}.")
    ik = _check_int(k, "k")
    if ik < 0:
        return 0.0
    return math.exp(ik * math.log(flam) - flam - math.lgamma(ik + 1))


def poisson_cdf(x: float, lam: float) -> float:
    flam = _check_finite(lam, "lam")
    if flam <= 0.0:
        raise ValueError(f"lam must be strictly positive (> 0); got {flam}.")
    fx = _check_finite(x, "x")
    if fx < 0.0:
        return 0.0
    k_max = math.floor(fx)
    return min(1.0, math.fsum(poisson_pmf(i, flam) for i in range(k_max + 1)))


def poisson_moments(lam: float) -> Dict[str, float]:
    flam = _check_finite(lam, "lam")
    if flam <= 0.0:
        raise ValueError(f"lam must be strictly positive (> 0); got {flam}.")
    return {"mean": flam, "variance": flam, "std": math.sqrt(flam)}


def uniform_pdf(x: float, a: float, b: float) -> float:
    fx = _check_finite(x, "x")
    fa = _check_finite(a, "a")
    fb = _check_finite(b, "b")
    if not (fa < fb):
        raise ValueError(f"Uniform distribution requires a < b; got a={fa}, b={fb}.")
    return 1.0 / (fb - fa) if fa <= fx <= fb else 0.0


def uniform_cdf(x: float, a: float, b: float) -> float:
    fx = _check_finite(x, "x")
    fa = _check_finite(a, "a")
    fb = _check_finite(b, "b")
    if not (fa < fb):
        raise ValueError(f"Uniform distribution requires a < b; got a={fa}, b={fb}.")
    if fx < fa:
        return 0.0
    if fx > fb:
        return 1.0
    return (fx - fa) / (fb - fa)


def uniform_moments(a: float, b: float) -> Dict[str, float]:
    fa = _check_finite(a, "a")
    fb = _check_finite(b, "b")
    if not (fa < fb):
        raise ValueError(f"Uniform distribution requires a < b; got a={fa}, b={fb}.")
    var = ((fb - fa) ** 2) / 12.0
    return {"mean": 0.5 * (fa + fb), "variance": var, "std": math.sqrt(var)}


def normal_pdf(x: float, mu: float = 0.0, sigma: float = 1.0) -> float:
    fx = _check_finite(x, "x")
    fmu = _check_finite(mu, "mu")
    fsig = _check_finite(sigma, "sigma")
    if fsig <= 0.0:
        raise ValueError(f"sigma must be strictly positive (> 0); got {fsig}.")
    z = (fx - fmu) / fsig
    return math.exp(-0.5 * z * z) / (fsig * math.sqrt(2.0 * math.pi))


def normal_cdf(x: float, mu: float = 0.0, sigma: float = 1.0) -> float:
    fx = _check_finite(x, "x")
    fmu = _check_finite(mu, "mu")
    fsig = _check_finite(sigma, "sigma")
    if fsig <= 0.0:
        raise ValueError(f"sigma must be strictly positive (> 0); got {fsig}.")
    z = (fx - fmu) / fsig
    return 0.5 * math.erfc(-z / math.sqrt(2.0))


def standardize(x: float, mu: float, sigma: float) -> float:
    fx = _check_finite(x, "x")
    fmu = _check_finite(mu, "mu")
    fsig = _check_finite(sigma, "sigma")
    if fsig <= 0.0:
        raise ValueError(f"sigma must be strictly positive (> 0); got {fsig}.")
    return (fx - fmu) / fsig


def main() -> None:
    print("1. Bernoulli(0.85):", bernoulli_pmf(1, 0.85), bernoulli_moments(0.85))
    print("2. Binomial(12, 0.25): PMF(3)=", round(binomial_pmf(3, 12, 0.25), 6),
          "CDF(3)=", round(binomial_cdf(3, 12, 0.25), 6), "moments=", binomial_moments(12, 0.25))
    print("3. Poisson(4.0): PMF(4)=", round(poisson_pmf(4, 4.0), 6),
          "CDF(2)=", round(poisson_cdf(2, 4.0), 6),
          "vs Binom(1000,0.004) PMF(4)=", round(binomial_pmf(4, 1000, 0.004), 6))
    print("4. Uniform(2, 10): pdf(5)=", uniform_pdf(5, 2, 10),
          "P(3<=X<=7)=", uniform_cdf(7, 2, 10) - uniform_cdf(3, 2, 10), "moments=", uniform_moments(2, 10))
    print("5. Normal(50, 4): z(56)=", standardize(56, 50, 4),
          "CDF(56)=", round(normal_cdf(56, 50, 4), 6),
          "P(46<=X<=54)=", round(normal_cdf(54, 50, 4) - normal_cdf(46, 50, 4), 6))


if __name__ == "__main__":
    main()
