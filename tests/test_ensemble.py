import numpy as np
import pytest

from stochsim import ensemble
from stochsim.ensemble import resolve_seed, run_ensemble
from stochsim.grid import sample_on_grid
from stochsim.model import compile_model
from stochsim.parser import parse_model
from stochsim.ssa import simulate


@pytest.fixture
def birth():
    return compile_model(parse_model("-> A; ks\nA = 4\nks = 15"))


def test_statistics_match_independent_child_runs_and_true_end_values(birth):
    result = run_ensemble(birth, 2.9, 1, 8, 258, keep_runs=2)
    assert result.species == ("A",)
    assert len(result.kept_runs) == 2
    np.testing.assert_array_equal(result.grid, [0, 1, 2])
    for index, child in enumerate(np.random.SeedSequence(258).spawn(8)):
        path = simulate(birth, 2.9, np.random.Generator(np.random.PCG64(child)))
        np.testing.assert_array_equal(result.final_values[index], path.counts[-1])
        np.testing.assert_array_equal(result.samples[index],
                                      sample_on_grid(path.times, path.counts, result.grid))
        if index < 2:
            np.testing.assert_array_equal(result.kept_runs[index].times, path.times)
            np.testing.assert_array_equal(result.kept_runs[index].counts, path.counts)
    assert np.any(result.final_values > result.samples[:, -1])
    np.testing.assert_allclose(result.mean, result.samples.mean(axis=0))
    np.testing.assert_allclose(result.sd, result.samples.std(axis=0, ddof=1))


def test_seed_replay_and_child_prefix(birth):
    first = run_ensemble(birth, 1, 0.2, 6, 42)
    replay = run_ensemble(birth, 1, 0.2, 6, "42")
    larger = run_ensemble(birth, 1, 0.2, 8, 42)
    np.testing.assert_array_equal(first.mean, replay.mean)
    np.testing.assert_array_equal(first.sd, replay.sd)
    np.testing.assert_array_equal(first.samples, larger.samples[:6])
    for a, b in zip(first.kept_runs, larger.kept_runs):
        np.testing.assert_array_equal(a.times, b.times)
        np.testing.assert_array_equal(a.counts, b.counts)


def test_blank_seed_is_reported_and_can_be_replayed(birth):
    first = run_ensemble(birth, 1, 0.5, 2, "  ")
    assert 0 <= first.seed < 2**32
    replay = run_ensemble(birth, 1, 0.5, 2, first.seed)
    np.testing.assert_array_equal(first.samples, replay.samples)


def test_streaming_matches_numpy_and_reports_omitted_samples(birth, monkeypatch):
    expected = run_ensemble(birth, 1, 0.1, 64, 12, keep_runs=0)
    monkeypatch.setattr(ensemble, "_ARRAY_BUDGET", 36 * 1024)
    streamed = run_ensemble(birth, 1, 0.1, 64, 12, keep_runs=0)
    assert streamed.samples is None
    assert "streamed" in streamed.storage_note
    np.testing.assert_array_equal(streamed.final_values, expected.final_values)
    np.testing.assert_allclose(streamed.mean, expected.samples.mean(axis=0))
    np.testing.assert_allclose(streamed.sd, expected.samples.std(axis=0, ddof=1))


def test_spread_of_small_changes_near_exact_count_limit():
    initial = 2**53 - 1_000
    model = compile_model(parse_model(f"-> A; k\nA={initial}\nk=1"))
    result = run_ensemble(model, 1, 0.25, 32, 4)
    changes = result.samples - initial
    np.testing.assert_allclose(result.sd, changes.std(axis=0, ddof=1))


def test_progress_and_cancellation(birth):
    reports = []

    def progress(completed, total):
        reports.append((completed, total))
        if completed == 2:
            raise RuntimeError("Cancelled")

    with pytest.raises(RuntimeError, match="Cancelled"):
        run_ensemble(birth, 1, 0.5, 4, 3, progress=progress)
    assert reports == [(0, 4), (1, 4), (2, 4)]


@pytest.mark.parametrize(("setting", "value"), [
    ("n_runs", 1), ("n_runs", 3.0), ("n_runs", True), ("keep_runs", -1),
    ("keep_runs", 0.5), ("dt", 3), ("dt", 0),
])
def test_bad_ensemble_controls(birth, setting, value):
    settings = dict(t_end=1, dt=1, n_runs=2, keep_runs=0)
    settings[setting] = value
    with pytest.raises(ValueError):
        run_ensemble(birth, seed=7, **settings)


@pytest.mark.parametrize("seed", [-1, 1.5, "bad", True])
def test_invalid_seeds(seed):
    with pytest.raises(ValueError, match="seed"):
        resolve_seed(seed)


def test_resource_limits_raise_instead_of_returning_partial_results(birth, monkeypatch):
    with pytest.raises(ValueError, match="progress callback"):
        run_ensemble(birth, 100, 1, 10_000, 1)
    with pytest.raises(ValueError, match="memory budget"):
        run_ensemble(birth, 1, 0.0000003, 2, 1)
    monkeypatch.setattr(ensemble, "_OVERLAY_BUDGET", 500)
    with pytest.raises(ValueError, match="incomplete"):
        run_ensemble(birth, 1, 0.5, 3, 1, keep_runs=3)


def test_boundary_only_model_has_empty_species_axis():
    model = compile_model(parse_model("$X -> ; k\nX=5\nk=1"))
    result = run_ensemble(model, 1, 0.5, 3, 9)
    assert result.samples.shape == (3, 3, 0)
    assert result.sd.shape == (3, 0)
    assert result.final_values.shape == (3, 0)


@pytest.mark.slow
def test_large_ensemble_streams_five_species_and_completes_with_progress():
    source = "-> S1 + S2 + S3 + S4 + S5; k\nk=0\n" + "\n".join(
        f"S{i}={i}" for i in range(1, 6))
    model = compile_model(parse_model(source))
    last = []

    def progress(completed, total):
        last[:] = [completed, total]

    result = run_ensemble(model, 100, 0.1, 10_000, 2, keep_runs=10, progress=progress)
    assert last == [10_000, 10_000]
    assert result.samples is None
    assert result.mean.shape == (1001, 5)
    assert np.all(result.mean == np.arange(1, 6))
    assert np.all(result.sd == 0)
