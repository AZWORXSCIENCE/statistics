"""
AZWORXSCIENCE — Mission 07: Sampling and Sampling Distributions (statistics.inference.sampling)
Version: 0.1.0 | License: NOASSERTION | Validation Level: L0

Pure-standard-library Python implementation of SRS, proportional stratified,
systematic, and cluster sampling; exact finite-population SE with FPC; and
deterministic Monte Carlo demonstrations of sampling variability, selection bias,
LLN running-mean convergence, and CLT skewness/SE decay.

Numerical Notes:
- All simulations use explicit local random.Random(seed) instances for
  reproducibility without mutating global RNG state.
- Clearly distinguishes exact analytical population parameters from Monte Carlo
  simulated sampling distributions.
"""

from __future__ import annotations

import math
import random
from typing import Dict, List, Optional, Sequence, Tuple


def _check_finite(val: float, name: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise TypeError(f"{name} must be a real number.")
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(f"{name} must be finite.")
    return fv


def _check_seq(seq: Sequence[float], min_len: int = 1, name: str = "population") -> List[float]:
    if seq is None or not isinstance(seq, (list, tuple)):
        raise TypeError(f"{name} must be a list or tuple.")
    if len(seq) < min_len:
        raise ValueError(f"{name} requires at least {min_len} element(s).")
    return [_check_finite(v, f"{name}[{i}]") for i, v in enumerate(seq)]


def standard_error_mean(sigma: float, n: int, population_size: Optional[int] = None) -> float:
    """Compute exact SE of the sample mean (with optional finite population correction)."""
    fsig = _check_finite(sigma, "sigma")
    if fsig < 0.0:
        raise ValueError("sigma must be non-negative.")
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("Sample size n must be a positive integer.")
    se = fsig / math.sqrt(n)
    if population_size is not None:
        if isinstance(population_size, bool) or not isinstance(population_size, int) or population_size < n:
            raise ValueError("population_size N must be an integer >= n.")
        if population_size == 1:
            return 0.0
        se *= math.sqrt((population_size - n) / (population_size - 1))
    return se


def simple_random_sample(
    population: Sequence[float],
    n: int,
    seed: int = 0,
    with_replacement: bool = False,
) -> List[float]:
    pop = _check_seq(population, min_len=1, name="population")
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("Sample size n must be a positive integer.")
    if not with_replacement and n > len(pop):
        raise ValueError("Sample size n cannot exceed population size N without replacement.")
    rng = random.Random(seed)
    if with_replacement:
        return [pop[rng.randrange(len(pop))] for _ in range(n)]
    return rng.sample(pop, n)


def stratified_random_sample(
    strata_dict: Dict[str, Sequence[float]],
    total_n: int,
    seed: int = 0,
) -> Tuple[List[float], Dict[str, int]]:
    """Proportional-allocation stratified SRS without replacement."""
    if not strata_dict:
        raise ValueError("strata_dict cannot be empty.")
    validated = {k: _check_seq(v, min_len=1, name=f"stratum[{k}]") for k, v in strata_dict.items()}
    N = sum(len(v) for v in validated.values())
    if isinstance(total_n, bool) or not isinstance(total_n, int) or total_n < len(validated) or total_n > N:
        raise ValueError("total_n must be an integer between number of strata and total N.")
    raw = {k: total_n * len(v) / N for k, v in validated.items()}
    alloc = {k: max(1, math.floor(raw[k])) for k in validated}
    while sum(alloc.values()) < total_n:
        rem_k = max(validated.keys(), key=lambda k: raw[k] - alloc[k])
        alloc[rem_k] += 1
    while sum(alloc.values()) > total_n:
        rem_k = min((k for k in validated if alloc[k] > 1), key=lambda k: raw[k] - alloc[k])
        alloc[rem_k] -= 1
    rng = random.Random(seed)
    sample: List[float] = []
    for k in sorted(validated.keys()):
        if alloc[k] > len(validated[k]):
            raise ValueError(f"Allocated size exceeds stratum {k} size.")
        sample.extend(rng.sample(validated[k], alloc[k]))
    return sample, alloc


def systematic_sample(population: Sequence[float], n: int, seed: int = 0) -> Tuple[List[float], List[int]]:
    pop = _check_seq(population, min_len=1, name="population")
    N = len(pop)
    if isinstance(n, bool) or not isinstance(n, int) or n < 1 or n > N:
        raise ValueError("n must be an integer in [1, N].")
    step = N / n
    rng = random.Random(seed)
    start = rng.uniform(0.0, step)
    indices = [int(math.floor(start + i * step)) % N for i in range(n)]
    return [pop[i] for i in indices], indices


def cluster_sample(
    clusters: Sequence[Sequence[float]],
    num_clusters: int,
    seed: int = 0,
) -> Tuple[List[float], List[int]]:
    if not clusters or isinstance(num_clusters, bool) or not isinstance(num_clusters, int):
        raise ValueError("Invalid cluster inputs.")
    if num_clusters < 1 or num_clusters > len(clusters):
        raise ValueError("num_clusters must be in [1, len(clusters)].")
    validated = [_check_seq(c, min_len=1, name=f"cluster[{i}]") for i, c in enumerate(clusters)]
    rng = random.Random(seed)
    chosen = sorted(rng.sample(range(len(validated)), num_clusters))
    sample: List[float] = []
    for idx in chosen:
        sample.extend(validated[idx])
    return sample, chosen


def build_ecological_population(seed: int = 20260703) -> Tuple[Dict[str, List[float]], List[float]]:
    """Construct synthetic 120-plot ecological biomass population across 3 elevation strata."""
    rng = random.Random(seed)
    strata = {
        "lowland": [round(20.0 + rng.gauss(0.0, 3.0), 2) for _ in range(40)],
        "midland": [round(35.0 + rng.gauss(0.0, 3.5), 2) for _ in range(40)],
        "highland": [round(50.0 + rng.gauss(0.0, 4.0), 2) for _ in range(40)],
    }
    return strata, strata["lowland"] + strata["midland"] + strata["highland"]


def lln_exponential_trajectory(rate: float = 0.5, checkpoints: Sequence[int] = (1, 10, 100, 1000, 5000), seed: int = 2026) -> Dict[int, float]:
    """Simulate Law of Large Numbers running mean for Exponential(rate)."""
    frate = _check_finite(rate, "rate")
    if frate <= 0.0:
        raise ValueError("rate must be strictly positive.")
    max_n = max(checkpoints)
    rng = random.Random(seed)
    running_sum = 0.0
    out: Dict[int, float] = {}
    cp_set = set(checkpoints)
    for i in range(1, max_n + 1):
        running_sum += rng.expovariate(frate)
        if i in cp_set:
            out[i] = running_sum / i
    return out


def main() -> None:
    strata, pop = build_ecological_population(20260703)
    N = len(pop)
    mu = math.fsum(pop) / N
    sigma = math.sqrt(math.fsum((x - mu) ** 2 for x in pop) / N)
    print(f"Synthetic Ecological Population (N={N}): mu={mu:.6f}, sigma={sigma:.6f}")

    se_srs_exact = standard_error_mean(sigma, 24, N)
    var_strat_exact = 0.0
    for vals in strata.values():
        Nh, nh = len(vals), 8
        mh = math.fsum(vals) / Nh
        sig2_h = math.fsum((x - mh) ** 2 for x in vals) / Nh
        var_strat_exact += ((Nh / N) ** 2) * (sig2_h / nh) * ((Nh - nh) / (Nh - 1))
    se_strat_exact = math.sqrt(var_strat_exact)

    B = 2000
    srs_means = [math.fsum(simple_random_sample(pop, 24, seed=1000 + b)) / 24 for b in range(B)]
    strat_means = [math.fsum(stratified_random_sample(strata, 24, seed=1000 + b)[0]) / 24 for b in range(B)]
    emp_se_srs = math.sqrt(math.fsum((m - math.fsum(srs_means) / B) ** 2 for m in srs_means) / (B - 1))
    emp_se_strat = math.sqrt(math.fsum((m - math.fsum(strat_means) / B) ** 2 for m in strat_means) / (B - 1))
    biased_mean = math.fsum(simple_random_sample(strata["lowland"], 24, seed=101)) / 24

    print(f"  SRS WOR (n=24):        exact SE={se_srs_exact:.6f}, simulated SE={emp_se_srs:.6f}")
    print(f"  Stratified WOR (n=24): exact SE={se_strat_exact:.6f}, simulated SE={emp_se_strat:.6f}")
    print(f"  Biased lowland draw:   mean={biased_mean:.4f} (selection bias={biased_mean - mu:.4f})")
    print("  LLN running mean (Exp rate=0.5, seed=2026):", {k: round(v, 4) for k, v in lln_exponential_trajectory().items()})

    rng_clt = random.Random(42)
    print("CLT Simulation on Exponential(rate=0.5, B=4000, seed=42):")
    for n_clt in (1, 4, 16, 64):
        means = [math.fsum(rng_clt.expovariate(0.5) for _ in range(n_clt)) / n_clt for _ in range(4000)]
        mb = math.fsum(means) / len(means)
        vb = math.fsum((x - mb) ** 2 for x in means) / len(means)
        sk = (math.fsum((x - mb) ** 3 for x in means) / len(means)) / (vb ** 1.5)
        print(f"  n={n_clt:2d}: emp_SE={math.sqrt(vb):.4f} (theo={2.0/math.sqrt(n_clt):.4f}), emp_skew={sk:.4f}")


if __name__ == "__main__":
    main()
