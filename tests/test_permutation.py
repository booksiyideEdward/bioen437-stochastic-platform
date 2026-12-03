"""Check matrix-based relabeling against re-slicing and measuring whole paths."""

import numpy as np
import pytest

from stochsim.permutation import permutation_test


def test_whole_path_permutations_against_direct_group_slices():
    n, draws, seed = 7, 281, 942
    times = [0, 0.5, 1.0, 1.5]
    species = ["A", "B"]
    paths = np.random.default_rng(13).integers(0, 7, (2*n, len(times), len(species))).cumsum(axis=1)
    # A very large group difference at time zero must have no effect on the test.
    paths[:n, 0] += 5000
    result = permutation_test(paths[:n], paths[n:], times, species, seed,
                              n_relabelings=draws, audit_old_rule=True)
    positive = paths[:, 1:]
    centered = positive - positive.mean(axis=0)
    kurtosis = np.mean(centered**4, axis=0) / np.mean(centered**2, axis=0)**2
    sd_se = positive.std(ddof=1, axis=0) * np.sqrt(
        2 * np.maximum(kurtosis - (n - 3)/(n - 1), 1/n) / (4*n))

    def direct(selected):
        p = positive[selected]
        r = np.delete(positive, selected, axis=0)
        z = (p.mean(axis=0) - r.mean(axis=0)) / np.sqrt((p.var(ddof=1, axis=0) + r.var(ddof=1, axis=0)) / n)
        sd_z = (p.std(ddof=1, axis=0) - r.std(ddof=1, axis=0)) / sd_se
        old_pass = np.all((np.abs(z.mean(axis=0)) < 0.5) & ((np.abs(z) <= 2).mean(axis=0) >= 0.9))
        return np.abs(z), np.abs(sd_z), old_pass

    observed = direct(np.arange(n))
    rng = np.random.default_rng(seed)
    null = [direct(rng.choice(2*n, size=n, replace=False)) for _ in range(draws)]
    for i, key in enumerate(("M", "S")):
        peaks = np.array([entry[i].max() for entry in null])
        value = observed[i].max()
        time, col = np.unravel_index(np.argmax(observed[i]), observed[i].shape)
        # Direct floating-point means can differ by roundoff on tied splits.
        count = np.count_nonzero((peaks > value) | np.isclose(peaks, value, rtol=1e-13, atol=0))
        assert result[key]["observed"] == pytest.approx(value)
        assert result[key]["time"] == times[time + 1]
        assert result[key]["species"] == species[col]
        assert result[key]["null_q95"] == pytest.approx(np.quantile(peaks, 0.95))
        assert result[key]["exceedances"] == count
        assert result[key]["p_value"] == (1 + count) / (1 + draws)
    failures = sum(not entry[2] for entry in null)
    assert result["old_mean_rule"]["failures"] == failures
    assert result["old_mean_rule"]["false_alarm_rate"] == failures / draws


def test_zero_over_zero_and_equal_groups_include_all_ties():
    for values in ([0, 0, 0], [2, 3, 4]):
        shared = np.array(values).reshape(3, 1, 1)
        result = permutation_test(shared, shared.copy(), [1], ["A"], 135, n_relabelings=75)
        assert result["passed"]
        for key in ("M", "S"):
            assert result[key]["observed"] == 0
            assert result[key]["exceedances"] == 75
            assert result[key]["p_value"] == 1


def test_complementary_relabelings_of_separated_constants_count_as_ties():
    a = np.full((3, 1, 1), 5)
    result = permutation_test(a, a+1, [1], ["A"], 345, n_relabelings=1000, audit_old_rule=True)
    rng = np.random.default_rng(345)
    count = 0
    for _ in range(1000):
        indices = rng.choice(6, size=3, replace=False)
        count += int(all(indices < 3) or all(indices >= 3))
    assert result["M"]["observed"] == result["M"]["null_q95"] == np.inf
    assert result["M"]["exceedances"] == count
    assert result["S"]["p_value"] == 1


def test_nonzero_spread_change_and_exact_alpha_boundary():
    p = np.tile([2, 8], 10).reshape(20, 1, 1)
    r = np.tile([4, 6], 10).reshape(20, 1, 1)
    for draws, should_pass in [(99, True), (100, False)]:
        result = permutation_test(p, r, [1], ["A"], 56, n_relabelings=draws)
        assert result["M"]["p_value"] == 1
        assert result["S"]["p_value"] == 1/(1 + draws)
        assert result["passed"] is should_pass
