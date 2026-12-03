from dataclasses import replace
from math import exp, inf

import numpy as np
import pytest

from stochsim import ssa
from stochsim.model import MAX_COUNT, compile_model
from stochsim.parser import parse_model
from stochsim.ssa import SimulationError, propensities, simulate


def compiled(text):
    return compile_model(parse_model(text))


class StubRng:
    def __init__(self, *uniforms):
        self.uniforms = iter(uniforms)

    def random(self):
        return next(self.uniforms)


@pytest.mark.parametrize(("reactants", "a", "expected"), [
    ("", 3, 2), ("A", 3, 6), ("A + B", 3, 30),
    ("2 A", 0, 0), ("2 A", 1, 0), ("2 A", 2, 2),
    ("$B + A", 3, 30), ("2 $B", 3, 20),
])
def test_propensity_forms(reactants, a, expected):
    model = compiled(f"{reactants} -> C; k\nk = 2\nA = {a}\nB = 5\nC = 0")
    assert propensities(model, model.initial) == [expected]


@pytest.mark.parametrize("choice", [0.6, 0.4])
def test_worked_example_and_threshold_tie(choice):
    model = compiled("-> A; k1\n-> B; k2\nA = 0\nB = 0\nk1 = 2\nk2 = 3")
    run = simulate(model, 0.2, StubRng(1 - exp(-1), choice))
    # Both threshold 3 and a tie exactly at 2 must choose the second reaction.
    np.testing.assert_array_equal(run.times, [0.0, 0.2])
    np.testing.assert_array_equal(run.counts, [[0, 0], [0, 1]])


def test_global_boundary_amount_holds_through_each_firing():
    model = compiled("X -> A; k\n-> $X; off\nX = 3\nA = 0\nk = 1\noff = 0")
    uniform_pair = (1 - exp(-1), 0.5)
    run = simulate(model, 0.7, StubRng(*uniform_pair, *uniform_pair, *uniform_pair))
    assert run.species == ("A",)
    np.testing.assert_allclose(run.times, [0, 1 / 3, 2 / 3])
    np.testing.assert_array_equal(run.counts[:, 0], [0, 1, 2])
    assert run.stop_reason == "end time reached"


def test_each_post_firing_change_conserves_total_in_closed_conversion():
    model = compiled("A -> B; k\nB -> A; k\nA = 24\nB = 0\nk = 2")
    run = simulate(model, 4, np.random.default_rng(11))
    assert run.times[0] == 0 and run.times[-1] <= 4
    assert np.all(np.diff(run.times) > 0)
    changes = {tuple(row) for row in np.diff(run.counts, axis=0)}
    assert changes == {(-1, 1), (1, -1)}
    assert run.counts.min() >= 0
    assert np.all(run.counts.sum(axis=1) == 24)


def test_absorbing_state_needs_no_random_numbers():
    model = compiled("A -> ; k\nA = 0\nk = 1")
    run = simulate(model, 20, StubRng())
    assert run.stop_reason == "no reaction possible"
    np.testing.assert_array_equal(run.times, [0.0])
    np.testing.assert_array_equal(run.counts, [[0]])


def test_seed_replays_times_and_counts():
    model = compiled("-> A; k\nA -> ; kd\nA = 6\nk = 4\nkd = .2")
    a, b, c = [simulate(model, 5, np.random.default_rng(seed)) for seed in [0, 0, 1]]
    np.testing.assert_array_equal(a.times, b.times)
    np.testing.assert_array_equal(a.counts, b.counts)
    assert not np.array_equal(a.times, c.times)


def test_limit_only_raises_when_another_firing_is_due():
    model = compiled("-> A; k\nA = 0\nk = 1")
    uniforms = [1 - exp(-1), 0.5] * 2
    assert len(simulate(model, 1.5, StubRng(*uniforms), max_firings=1).times) == 2
    with pytest.raises(SimulationError, match="limit of 1 firings at time 1"):
        simulate(model, 2, StubRng(*uniforms), max_firings=1)


def test_trajectory_byte_limit_reports_where_it_stopped(monkeypatch):
    model = compiled("-> A; k\nA = 0\nk = 1")
    monkeypatch.setattr(ssa, "TRAJECTORY_BYTE_LIMIT", 32)  # Two (time, A) rows
    with pytest.raises(SimulationError, match="memory limit reached at time 1"):
        simulate(model, 2, StubRng(*([1 - exp(-1), 0.5] * 2)))


def test_all_fixed_model_keeps_event_times():
    model = compiled("$X -> ; k\nX = 1\nk = 1")
    run = simulate(model, 1, StubRng(1 - exp(-1), 0.0))
    assert run.counts.shape == (2, 0)
    np.testing.assert_array_equal(run.times, [0, 1])


def test_zero_waiting_draw_is_redrawn():
    model = compiled("-> A; k\nA = 0\nk = 1")
    run = simulate(model, 1, StubRng(0.0, 1 - exp(-1), 0.0))
    np.testing.assert_array_equal(run.times, [0, 1])


def test_rounded_threshold_falls_back_to_last_positive_channel():
    model = compiled("-> A; k\n-> B; off\nA = 0\nB = 0\nk = 1e-308\noff = 0")
    # Multiplication rounds the threshold up to the full (subnormal) total.
    high = float(np.nextafter(1., 0.))
    assert high * 1e-308 == 1e-308
    end = 1 / 1e-308
    run = simulate(model, end, StubRng(1 - exp(-1), high))
    np.testing.assert_array_equal(run.counts[-1], [1, 0])


@pytest.mark.parametrize("rate", [-1, inf])
def test_invalid_propensity_raises(rate):
    model = compiled("-> A; k\nA = 0\nk = 1")
    model = replace(model, channels=((rate, -1, -1),))
    with pytest.raises(SimulationError, match="propensity"):
        simulate(model, 1, StubRng())


def test_total_propensity_overflow_raises():
    model = compiled("-> A; k\n-> A; k\nA = 0\nk = 1e308")
    with pytest.raises(SimulationError, match="total propensity"):
        simulate(model, 1, StubRng())


def test_unrepresentably_short_wait_raises_instead_of_recording_duplicate_time():
    model = compiled("-> A; ks\nA -> ; kd\nA = 0\nks = 1\nkd = 1e300")
    with pytest.raises(SimulationError, match="too close to distinguish at time 1"):
        simulate(model, 2, StubRng(*([1 - exp(-1), 0.0] * 2)))


@pytest.mark.parametrize(("initial", "change"), [(0, -1), (MAX_COUNT, 1)])
def test_out_of_range_update_raises(initial, change):
    model = compiled(f"-> A; k\nA = {initial}\nk = 1")
    model = replace(model, updates=(((0, change),),))
    with pytest.raises(SimulationError, match="negative count|exceeds"):
        simulate(model, 1, StubRng(1 - exp(-1), 0.1))


@pytest.mark.parametrize("end", [-1, inf, float("nan"), 10**1000, "3", True])
def test_invalid_end_time_raises_before_simulating(end):
    model = compiled("A -> ; k\nA = 0\nk = 1")
    with pytest.raises(ValueError, match="End time"):
        simulate(model, end, StubRng())
