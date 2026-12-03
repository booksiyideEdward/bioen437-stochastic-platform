"""Fixed-seed checks against analytical distributions of simple reaction systems."""

from math import exp, sqrt

import numpy as np
import pytest

from stochsim.model import compile_model
from stochsim.parser import parse_model
from stochsim.ssa import simulate


pytestmark = pytest.mark.slow


def runs(text, end, n, seed):
    model = compile_model(parse_model(text))
    for child in np.random.SeedSequence(seed).spawn(n):
        yield simulate(model, end, np.random.Generator(np.random.PCG64(child)))


def test_decay_mean():
    n, a0, k, end = 700, 40, 0.4, 3
    text = f"A -> ; k\nA = {a0}\nk = {k}"
    final = [run.counts[-1, 0] for run in runs(text, end, n, 1024)]
    survival = exp(-k * end)
    # Each molecule independently survives to T with this probability (binomial).
    expected = a0 * survival
    standard_error = sqrt(a0 * survival * (1 - survival) / n)
    assert abs(np.mean(final) - expected) <= 5 * standard_error


def test_birth_death_mean():
    n, ks, kd, end = 800, 10, 0.1, 8
    text = f"-> A; ks\nA -> ; kd\nA = 0\nks = {ks}\nkd = {kd}"
    final = [run.counts[-1, 0] for run in runs(text, end, n, 2048)]
    expected = (ks / kd) * (1 - exp(-kd * end))
    standard_error = sqrt(expected / n)  # Poisson variance equals its mean.
    assert abs(np.mean(final) - expected) <= 5 * standard_error


def test_one_homodimer_pair_mean_wait():
    n, k = 1800, 0.8
    text = f"2 A -> ; k\nA = 2\nk = {k}"
    end = 50 / k  # Probability of censoring one exponential wait is exp(-50).
    waits = []
    for run in runs(text, end, n, 4096):
        assert run.times.size == 2  # Every wait in this sample was observed.
        waits.append(run.times[1])
    expected = 1 / k
    standard_error = expected / sqrt(n)
    assert abs(np.mean(waits) - expected) <= 5 * standard_error
