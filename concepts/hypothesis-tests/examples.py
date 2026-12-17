"""
AZWORXSCIENCE — Mission 07: Hypothesis Testing (statistics.inference.hypothesis-tests)
Version: 0.1.0 | License: NOASSERTION | Validation Level: L0

Pure-standard-library Python implementation of one-sample z-test, one-sample
Student's t-test, Welch's two-sample t-test, Cohen's d & Hedges' g effect sizes,
exact analytical two-sided z-test power, and Bonferroni / Benjamini-Hochberg
multiple-testing p-value adjustments.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Sequence


def _check_finite(val: float, name: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise TypeError(f"{name} must be a real number.")
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(f"{name} must be finite.")
    return fv


def _check_seq(data: Sequence[float], min_len: int = 1, name: str = "data") -> List[float]:
    if data is None or not isinstance(data, (list, tuple)):
        raise TypeError(f"{name} must be a list or tuple.")
    if len(data) < min_len:
        raise ValueError(f"{name} requires at least {min_len} observation(s).")
    return [_check_finite(v, f"{name}[{i}]") for i, v in enumerate(data)]


def normal_cdf(z: float) -> float:
    return 0.5 * math.erfc(-_check_finite(z, "z") / math.sqrt(2.0))


def normal_inv_cdf(p: float) -> float:
    fp = _check_finite(p, "p")
    if not (0.0 < fp < 1.0):
        raise ValueError("p must lie strictly in (0, 1).")
    if fp == 0.5:
        return 0.0
    sign = 1.0 if fp > 0.5 else -1.0
    q = fp if fp > 0.5 else 1.0 - fp
    lo, hi = 0.0, 1.0
    while normal_cdf(hi) < q:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if normal_cdf(mid) < q:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-15 * max(1.0, abs(mid)):
            break
    return sign * 0.5 * (lo + hi)


def _betacf(a: float, b: float, x: float, max_iter: int = 300, eps: float = 1e-15) -> float:
    fpmin = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    d = 1.0 / (fpmin if abs(d) < fpmin else d)
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 / (fpmin if abs(1.0 + aa * d) < fpmin else 1.0 + aa * d)
        c = fpmin if abs(1.0 + aa / c) < fpmin else 1.0 + aa / c
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 / (fpmin if abs(1.0 + aa * d) < fpmin else 1.0 + aa * d)
        c = fpmin if abs(1.0 + aa / c) < fpmin else 1.0 + aa / c
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def student_t_cdf(t: float, df: float) -> float:
    ft, fdf = _check_finite(t, "t"), _check_finite(df, "df")
    if fdf <= 0.0:
        raise ValueError("df must be strictly positive.")
    if ft == 0.0:
        return 0.5
    x = fdf / (fdf + ft * ft)
    a, b = 0.5 * fdf, 0.5
    if x <= 0.0:
        ib = 0.0
    elif x >= 1.0:
        ib = 1.0
    else:
        bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
        ib = bt * _betacf(a, b, x) / a if x < (a + 1.0) / (a + b + 2.0) else 1.0 - bt * _betacf(b, a, 1.0 - x) / b
    return 1.0 - 0.5 * ib if ft > 0.0 else 0.5 * ib


def one_sample_z_test(xbar: float, mu0: float, sigma: float, n: int, alternative: str = "two-sided") -> Dict[str, Any]:
    fx, fm0, fs = _check_finite(xbar, "xbar"), _check_finite(mu0, "mu0"), _check_finite(sigma, "sigma")
    if fs <= 0.0:
        raise ValueError("sigma must be strictly positive.")
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer.")
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError("alternative must be 'two-sided', 'greater', or 'less'.")
    se = fs / math.sqrt(n)
    z = (fx - fm0) / se
    if alternative == "two-sided":
        pval = 2.0 * (1.0 - normal_cdf(abs(z)))
    elif alternative == "greater":
        pval = 1.0 - normal_cdf(z)
    else:
        pval = normal_cdf(z)
    return {"z": z, "se": se, "p_value": pval, "cohen_d": (fx - fm0) / fs, "alternative": alternative}


def one_sample_t_test(data: Sequence[float], mu0: float, alternative: str = "two-sided") -> Dict[str, Any]:
    xs = _check_seq(data, min_len=2, name="data")
    fm0 = _check_finite(mu0, "mu0")
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError("alternative must be 'two-sided', 'greater', or 'less'.")
    n = len(xs)
    xbar = math.fsum(xs) / n
    s = math.sqrt(math.fsum((x - xbar) ** 2 for x in xs) / (n - 1))
    if s == 0.0:
        raise ValueError("Zero sample variance: one-sample t-statistic is undefined.")
    se = s / math.sqrt(n)
    t_stat = (xbar - fm0) / se
    df = float(n - 1)
    if alternative == "two-sided":
        pval = 2.0 * (1.0 - student_t_cdf(abs(t_stat), df))
    elif alternative == "greater":
        pval = 1.0 - student_t_cdf(t_stat, df)
    else:
        pval = student_t_cdf(t_stat, df)
    return {"mean": xbar, "sd": s, "se": se, "t": t_stat, "df": df, "p_value": pval, "cohen_d": (xbar - fm0) / s}


def welch_two_sample_t_test(x: Sequence[float], y: Sequence[float], alternative: str = "two-sided") -> Dict[str, Any]:
    xs = _check_seq(x, min_len=2, name="x")
    ys = _check_seq(y, min_len=2, name="y")
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError("alternative must be 'two-sided', 'greater', or 'less'.")
    nx, ny = len(xs), len(ys)
    mx, my = math.fsum(xs) / nx, math.fsum(ys) / ny
    vx = math.fsum((v - mx) ** 2 for v in xs) / (nx - 1)
    vy = math.fsum((v - my) ** 2 for v in ys) / (ny - 1)
    se2 = vx / nx + vy / ny
    if se2 == 0.0:
        raise ValueError("Zero combined variance: Welch t-statistic is undefined.")
    se = math.sqrt(se2)
    t_stat = (mx - my) / se
    df_w = (se2 * se2) / (((vx / nx) ** 2) / (nx - 1) + ((vy / ny) ** 2) / (ny - 1))
    if alternative == "two-sided":
        pval = 2.0 * (1.0 - student_t_cdf(abs(t_stat), df_w))
    elif alternative == "greater":
        pval = 1.0 - student_t_cdf(t_stat, df_w)
    else:
        pval = student_t_cdf(t_stat, df_w)
    sp = math.sqrt(((nx - 1) * vx + (ny - 1) * vy) / (nx + ny - 2))
    cohen_d = (mx - my) / sp
    hedges_g = cohen_d * (1.0 - 3.0 / (4.0 * (nx + ny - 2) - 1.0))
    return {"diff": mx - my, "t": t_stat, "df": df_w, "p_value": pval, "cohen_d": cohen_d, "hedges_g": hedges_g}


def z_test_power_two_sided(delta: float, sigma: float, n: int, alpha: float = 0.05) -> float:
    fd, fs, fa = _check_finite(delta, "delta"), _check_finite(sigma, "sigma"), _check_finite(alpha, "alpha")
    if fs <= 0.0 or not (0.0 < fa < 1.0):
        raise ValueError("Requires sigma > 0 and alpha in (0, 1).")
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer.")
    z_crit = normal_inv_cdf(1.0 - fa / 2.0)
    ncp = fd / (fs / math.sqrt(n))
    return (1.0 - normal_cdf(z_crit - ncp)) + normal_cdf(-z_crit - ncp)


def bonferroni_adjust(p_values: Sequence[float]) -> List[float]:
    ps = _check_seq(p_values, min_len=1, name="p_values")
    for p in ps:
        if p < 0.0 or p > 1.0:
            raise ValueError("All p-values must lie in [0, 1].")
    m = len(ps)
    return [min(1.0, p * m) for p in ps]


def benjamini_hochberg_adjust(p_values: Sequence[float]) -> List[float]:
    ps = _check_seq(p_values, min_len=1, name="p_values")
    for p in ps:
        if p < 0.0 or p > 1.0:
            raise ValueError("All p-values must lie in [0, 1].")
    m = len(ps)
    order = sorted(enumerate(ps), key=lambda kv: kv[1])
    adj = [0.0] * m
    running_min = 1.0
    for idx_pos in range(m - 1, -1, -1):
        orig_i, pval = order[idx_pos]
        running_min = min(running_min, pval * m / (idx_pos + 1))
        adj[orig_i] = running_min
    return adj


def main() -> None:
    print("5A One-sample z-test:", one_sample_z_test(504.8, 500.0, 12.0, 36))
    insul = [41.2, 42.5, 40.8, 43.1, 41.9, 42.0, 40.5, 42.8, 41.6, 42.6]
    print("5B One-sample t-test:", one_sample_t_test(insul, 40.0))
    grp_a = [32.4, 34.1, 33.5, 31.8, 35.0, 32.9, 33.7, 34.6]
    grp_b = [29.5, 31.2, 30.8, 28.9, 32.1, 30.4, 29.8, 31.3]
    print("5C Welch two-sample t-test:", welch_two_sample_t_test(grp_a, grp_b))
    print("5D Power (delta=4, sigma=12, n=36, alpha=0.05):", round(z_test_power_two_sided(4.0, 12.0, 36, 0.05), 6))
    print("5E Practical vs Stat Sig (delta=0.2, n=25000):", one_sample_z_test(500.2, 500.0, 12.0, 25000))
    raw_p = [0.004, 0.018, 0.039, 0.140, 0.620]
    print("5F Multiplicity — Bonferroni:", bonferroni_adjust(raw_p), "BH-FDR:", benjamini_hochberg_adjust(raw_p))


if __name__ == "__main__":
    main()
