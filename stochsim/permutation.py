"""Whole-trajectory permutation tests for the V2 comparisons."""

import numpy as np


B = 9_999
ALPHA = 0.01
_BATCH = 128


def _scores(selected, totals, n, sd_se):
    """Recover each group's moments from sums of counts and squared counts."""
    sums_p, squares_p = np.split(selected, 2, axis=1)
    sums_r, squares_r = np.split(totals - selected, 2, axis=1)
    var_p = np.maximum(squares_p - sums_p**2 / n, 0) / (n - 1)
    var_r = np.maximum(squares_r - sums_r**2 / n, 0) / (n - 1)
    mean_se = np.sqrt((var_p + var_r) / n)
    difference = (sums_p - sums_r) / n
    # A difference between distinct constant groups has infinite |z|.
    # When both groups are the same constant, both statistics are zero.
    with np.errstate(divide="ignore", invalid="ignore"):
        z_mean = np.where(difference == 0, 0, difference / mean_se)
    sd_difference = np.sqrt(var_p) - np.sqrt(var_r)
    z_sd = np.divide(sd_difference, sd_se, out=np.zeros_like(sd_difference), where=sd_se > 0)
    return z_mean, z_sd, mean_se


def _peak(scores, null, times, species):
    index = np.argmax(np.abs(scores))
    time_index, species_index = divmod(int(index), len(species))
    observed = float(abs(scores.flat[index]))
    count = int(np.count_nonzero(null >= observed))
    # Linear interpolation at the 95th percentile, including an infinite upper endpoint.
    rank = 0.95 * (len(null) - 1)
    ordered = np.sort(null)
    lower, upper = ordered[int(rank)], ordered[int(np.ceil(rank))]
    q95 = upper if lower == upper else lower + (rank % 1) * (upper - lower)
    return {
        "observed": observed, "time": float(times[time_index]), "species": str(species[species_index]),
        "null_q95": float(q95), "exceedances": count, "p_value": (1 + count) / (1 + len(null)),
    }


def permutation_test(platform, reference, grid, species, seed, *, n_relabelings=B,
                     audit_old_rule=False):
    """Compare gridded ensembles of equal size. Axes are run, time and species.

    Each relabeling splits complete paths into two groups. The pooled SD and
    kurtosis used to scale the SD difference are invariant to this split.
    The two maxima span all species and all strictly positive grid times.
    """
    platform, reference = np.asarray(platform), np.asarray(reference)
    grid = np.asarray(grid)
    if (platform.ndim != 3 or reference.shape != platform.shape or len(platform) < 2
            or platform.shape[1:] != (grid.size, len(species)) or grid.ndim != 1
            or not len(species) or not np.any(grid > 0)):
        raise ValueError("Provide equally sized groups of at least two paths on the same grid and species.")
    if not isinstance(n_relabelings, (int, np.integer)) or n_relabelings < 1:
        raise ValueError("Use at least one whole-run relabeling.")
    n = len(platform)
    times = grid[grid > 0]
    pool = np.concatenate((platform[:, grid > 0], reference[:, grid > 0]))
    pool = pool.reshape(2 * n, -1).astype(np.float64)
    # An integer origin near the pooled mean keeps count sums and squares exact
    # for ordinary molecule counts, including for complementary assignments.
    pool -= pool[0].copy()
    pool -= np.rint(pool.mean(axis=0))
    centered = pool - pool.mean(axis=0)
    m2 = np.mean(centered**2, axis=0)
    m4 = np.mean(centered**4, axis=0)
    kurtosis = np.divide(m4, m2**2, out=np.zeros_like(m4), where=m2 > 0)
    pooled_sd = np.sqrt(m2 * (2 * n) / (2 * n - 1))
    sd_se = pooled_sd * np.sqrt(np.maximum(kurtosis - (n - 3) / (n - 1), 1 / n) / (2 * n))

    moments = np.concatenate((pool, pool**2), axis=1)
    totals = moments.sum(axis=0)
    observed_mean, observed_sd, _ = _scores(moments[:n].sum(axis=0, keepdims=True), totals, n, sd_se)
    rng = np.random.default_rng(seed)
    null_mean = np.empty(n_relabelings)
    null_sd = np.empty(n_relabelings)
    failures = 0
    for start in range(0, n_relabelings, _BATCH):
        end = min(start + _BATCH, n_relabelings)
        selected = np.zeros((end - start, 2 * n))
        for row in selected:
            row[rng.choice(2 * n, size=n, replace=False)] = 1
        z_mean, z_sd, mean_se = _scores(selected @ moments, totals, n, sd_se)
        null_mean[start:end] = np.abs(z_mean).max(axis=1)
        null_sd[start:end] = np.abs(z_sd).max(axis=1)
        if audit_old_rule:
            # Stage 2 required all positive times to have defined z, coverage
            # >= 90%, and |time-averaged z| < 0.5, independently for each species.
            curves = z_mean.reshape(len(selected), len(times), len(species))
            coverage = (np.abs(curves) <= 2).mean(axis=1)
            with np.errstate(invalid="ignore"):
                mean_z = curves.mean(axis=1)
            passed = (coverage >= 0.90) & (np.abs(mean_z) < 0.5)
            failures += int((~passed.all(axis=1) | (mean_se == 0).any(axis=1)).sum())

    mean = _peak(observed_mean, null_mean, times, species)
    sd = _peak(observed_sd, null_sd, times, species)
    result = {
        "seed": seed, "B": n_relabelings, "alpha": ALPHA, "M": mean, "S": sd,
        "passed": mean["p_value"] >= ALPHA and sd["p_value"] >= ALPHA,
    }
    if audit_old_rule:
        result["old_mean_rule"] = {
            "failures": failures, "false_alarm_rate": failures / n_relabelings,
            "description": "A relabeling fails if any species misses the old mean-curve rule. "
                           "The SD part would require a fresh bootstrap for each relabeling.",
        }
    return result
