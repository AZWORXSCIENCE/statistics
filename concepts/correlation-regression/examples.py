"""
AZWORXSCIENCE — Mission 07: Correlation and Simple Linear Regression
Concept ID: statistics.modeling.correlation-regression | Version: 0.1.0 | License: NOASSERTION

Pure-standard-library Python implementation of sample covariance, Pearson r,
Spearman rank correlation (with midrank tie handling), OLS simple linear
regression, SST/SSR/SSE decomposition, slope t-test, confidence & prediction
intervals, leverage h_ii, Cook's distance D_i, and a confounding simulation.
"""

from __future__ import annotations

import math
import random
from typing import Any, Dict, List, Sequence, Tuple


def _check_finite(val: float, name: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise TypeError(f"{name} must be a real number.")
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(f"{name} must be finite.")
    return fv


def _check_paired(x: Sequence[float], y: Sequence[float], min_len: int = 2) -> Tuple[List[float], List[float]]:
    if x is None or y is None or not isinstance(x, (list, tuple)) or not isinstance(y, (list, tuple)):
        raise TypeError("x and y must be lists or tuples of finite real numbers.")
    if len(x) != len(y):
        raise ValueError(f"x and y must have identical lengths; got {len(x)} and {len(y)}.")
    if len(x) < min_len:
        raise ValueError(f"Requires at least {min_len} paired observations; got {len(x)}.")
    xs = [_check_finite(v, f"x[{i}]") for i, v in enumerate(x)]
    ys = [_check_finite(v, f"y[{i}]") for i, v in enumerate(y)]
    return xs, ys


def _betacf(a: float, b: float, x: float, max_iter: int = 300, eps: float = 1e-15) -> float:
    fpmin = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 / (fpmin if abs(1.0 - qab * x / qap) < fpmin else 1.0 - qab * x / qap)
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
    if df <= 0.0:
        raise ValueError("df must be > 0.")
    if t == 0.0:
        return 0.5
    x = df / (df + t * t)
    a, b = 0.5 * df, 0.5
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
    ib = bt * _betacf(a, b, x) / a if x < (a + 1.0) / (a + b + 2.0) else 1.0 - bt * _betacf(b, a, 1.0 - x) / b
    return 1.0 - 0.5 * ib if t > 0.0 else 0.5 * ib


def student_t_inv_cdf(p: float, df: float) -> float:
    if df <= 0.0 or not (0.0 < p < 1.0):
        raise ValueError("Requires df > 0 and p in (0, 1).")
    if p == 0.5:
        return 0.0
    sign = 1.0 if p > 0.5 else -1.0
    q = p if p > 0.5 else 1.0 - p
    lo, hi = 0.0, 1.0
    while student_t_cdf(hi, df) < q:
        hi *= 2.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if student_t_cdf(mid, df) < q:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-14 * max(1.0, abs(mid)):
            break
    return sign * 0.5 * (lo + hi)


def sample_covariance(x: Sequence[float], y: Sequence[float]) -> float:
    xs, ys = _check_paired(x, y, min_len=2)
    n = len(xs)
    mx, my = math.fsum(xs) / n, math.fsum(ys) / n
    return math.fsum((xi - mx) * (yi - my) for xi, yi in zip(xs, ys)) / (n - 1)


def pearson_correlation(x: Sequence[float], y: Sequence[float]) -> float:
    xs, ys = _check_paired(x, y, min_len=2)
    n = len(xs)
    mx, my = math.fsum(xs) / n, math.fsum(ys) / n
    sxx = math.fsum((xi - mx) ** 2 for xi in xs)
    syy = math.fsum((yi - my) ** 2 for yi in ys)
    if sxx == 0.0 or syy == 0.0:
        raise ValueError("Pearson correlation is undefined when either variable is constant.")
    sxy = math.fsum((xi - mx) * (yi - my) for xi, yi in zip(xs, ys))
    return max(-1.0, min(1.0, sxy / math.sqrt(sxx * syy)))


def average_ranks(values: Sequence[float]) -> List[float]:
    n = len(values)
    indexed = sorted(enumerate(values), key=lambda kv: kv[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[indexed[k][0]] = avg_r
        i = j + 1
    return ranks


def spearman_correlation(x: Sequence[float], y: Sequence[float]) -> float:
    xs, ys = _check_paired(x, y, min_len=2)
    return pearson_correlation(average_ranks(xs), average_ranks(ys))


def simple_linear_regression(x: Sequence[float], y: Sequence[float]) -> Dict[str, Any]:
    """Fit OLS y = b0 + b1*x with full diagnostics (leverage h_ii and Cook's D_i)."""
    xs, ys = _check_paired(x, y, min_len=3)
    n = len(xs)
    mx, my = math.fsum(xs) / n, math.fsum(ys) / n
    sxx = math.fsum((xi - mx) ** 2 for xi in xs)
    if sxx == 0.0:
        raise ValueError("OLS slope is undefined when predictor x has zero variance.")
    syy = math.fsum((yi - my) ** 2 for yi in ys)
    sxy = math.fsum((xi - mx) * (yi - my) for xi, yi in zip(xs, ys))
    b1 = sxy / sxx
    b0 = my - b1 * mx
    fitted = [b0 + b1 * xi for xi in xs]
    residuals = [yi - yhi for yi, yhi in zip(ys, fitted)]
    sse = math.fsum(e * e for e in residuals)
    ssr = math.fsum((yhi - my) ** 2 for yhi in fitted)
    r2 = 1.0 - sse / syy if syy > 0.0 else 1.0
    mse = sse / (n - 2)
    s_e = math.sqrt(mse)
    se_b1 = s_e / math.sqrt(sxx)
    se_b0 = s_e * math.sqrt(1.0 / n + (mx * mx) / sxx)
    if se_b1 > 0.0:
        t_b1 = b1 / se_b1
        p_b1 = 2.0 * (1.0 - student_t_cdf(abs(t_b1), n - 2))
    elif b1 == 0.0:
        t_b1 = 0.0
        p_b1 = 1.0
    else:
        t_b1 = math.copysign(float("inf"), b1)
        p_b1 = 0.0
    leverage = [1.0 / n + ((xi - mx) ** 2) / sxx for xi in xs]
    cooks_d = [
        ((residuals[i] ** 2) / (2.0 * mse)) * (leverage[i] / ((1.0 - leverage[i]) ** 2))
        if mse > 0.0 and leverage[i] < 1.0 else 0.0
        for i in range(n)
    ]
    return {
        "n": n, "x_mean": mx, "y_mean": my, "sxx": sxx, "syy": syy, "sxy": sxy,
        "b0": b0, "b1": b1, "r2": r2, "sst": syy, "ssr": ssr, "sse": sse,
        "mse": mse, "residual_se": s_e, "se_b0": se_b0, "se_b1": se_b1,
        "t_b1": t_b1, "p_b1": p_b1, "fitted": fitted, "residuals": residuals,
        "leverage": leverage, "cooks_d": cooks_d, "x_min": min(xs), "x_max": max(xs),
    }


def predict_intervals(model: Dict[str, Any], x0: float, conf_level: float = 0.95) -> Dict[str, Any]:
    fx0 = _check_finite(x0, "x0")
    fc = _check_finite(conf_level, "conf_level")
    if not (0.0 < fc < 1.0):
        raise ValueError("conf_level must lie strictly in (0, 1).")
    n = model["n"]
    yhat = model["b0"] + model["b1"] * fx0
    lev0 = 1.0 / n + ((fx0 - model["x_mean"]) ** 2) / model["sxx"]
    t_crit = student_t_inv_cdf(0.5 * (1.0 + fc), n - 2)
    se_ci = model["residual_se"] * math.sqrt(lev0)
    se_pi = model["residual_se"] * math.sqrt(1.0 + lev0)
    is_extrap = fx0 < model["x_min"] or fx0 > model["x_max"]
    return {
        "x0": fx0, "yhat": yhat, "is_extrapolation": is_extrap,
        "ci": (yhat - t_crit * se_ci, yhat + t_crit * se_ci),
        "pi": (yhat - t_crit * se_pi, yhat + t_crit * se_pi),
    }


def partial_correlation(x: Sequence[float], y: Sequence[float], z: Sequence[float]) -> float:
    r_xy = pearson_correlation(x, y)
    r_xz = pearson_correlation(x, z)
    r_yz = pearson_correlation(y, z)
    denom = math.sqrt((1.0 - r_xz * r_xz) * (1.0 - r_yz * r_yz))
    if denom == 0.0:
        raise ValueError("Confounder Z is perfectly collinear with X or Y.")
    return (r_xy - r_xz * r_yz) / denom


def main() -> None:
    x6 = [2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0]
    y6 = [5.1, 8.9, 13.2, 16.8, 21.3, 24.7, 29.1, 32.9]
    fit = simple_linear_regression(x6, y6)
    print(f"6A OLS Heater Power: b0={fit['b0']:.6f}, b1={fit['b1']:.6f}, R^2={fit['r2']:.6f}, p(b1)={fit['p_b1']:.4e}")
    print("  Interpolation x0=10:", predict_intervals(fit, 10.0, 0.95))
    print("  Extrapolation x0=30:", predict_intervals(fit, 30.0, 0.95))
    fit_inf = simple_linear_regression(x6 + [30.0], y6 + [20.0])
    print(f"6C With Outlier (30,20): b1={fit_inf['b1']:.6f}, R^2={fit_inf['r2']:.6f}, h_last={fit_inf['leverage'][-1]:.4f}, Cook_D={fit_inf['cooks_d'][-1]:.4f}")
    rng = random.Random(20260706)
    z_temp = [20.0 + 0.4 * i + rng.gauss(0.0, 0.5) for i in range(40)]
    x_fan = [100.0 + 15.0 * z + rng.gauss(0.0, 8.0) for z in z_temp]
    y_evap = [0.5 + 0.25 * z + rng.gauss(0.0, 0.25) for z in z_temp]
    print(f"6D Confounding: r(X,Y)={pearson_correlation(x_fan, y_evap):.6f}, partial r(X,Y|Z)={partial_correlation(x_fan, y_evap, z_temp):.6f}")


if __name__ == "__main__":
    main()
