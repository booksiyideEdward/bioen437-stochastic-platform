import csv
from datetime import datetime, timezone
from importlib.util import find_spec
from io import StringIO
import json
from pathlib import Path
from sys import float_info

import numpy as np
import pytest

from stochsim import __version__
from stochsim.ensemble import run_ensemble
from stochsim.export import ensemble_csv, run_settings, to_antimony, trajectory_csv
from stochsim.model import compile_model
from stochsim.parser import parse_model
from stochsim.ssa import simulate


SECTION2 = Path(__file__).resolve().parents[1] / "examples" / "section2_example.txt"


def test_single_csv_round_trips_every_event():
    model = compile_model(parse_model(SECTION2.read_text()))
    run = simulate(model, 3, np.random.Generator(np.random.PCG64(437)))
    rows = list(csv.reader(StringIO(trajectory_csv(run))))
    assert rows[0] == ["time", "A", "B", "C", "D"]
    assert rows[1] == ["0.0", "100", "50", "0", "0"]
    assert 0 < run.times[-1] < 3
    np.testing.assert_array_equal([float(row[0]) for row in rows[1:]], run.times)
    np.testing.assert_array_equal([[int(x) for x in row[1:]] for row in rows[1:]], run.counts)


def test_ensemble_csv_round_trips_all_grid_statistics():
    compiled = compile_model(parse_model(SECTION2.read_text()))
    result = run_ensemble(compiled, 2.5, 1, 7, 23)
    rows = list(csv.reader(StringIO(ensemble_csv(result))))
    assert rows[0] == ["time", "A_mean", "A_sd", "B_mean", "B_sd",
                       "C_mean", "C_sd", "D_mean", "D_sd"]
    data = np.array(rows[1:], dtype=float)
    np.testing.assert_array_equal(data[:, 0], [0, 1, 2])
    np.testing.assert_array_equal(data[:, 1::2], result.mean)
    np.testing.assert_array_equal(data[:, 2::2], result.sd)


def test_section2_antimony_reaction_laws_and_initial_state():
    lines = to_antimony(parse_model(SECTION2.read_text())).splitlines()
    expected = [
        "J1: A + B -> C; k1*A*B;",
        "J2: C -> A + B; k2*C;",
        "J3: 2 A -> D; k3*A*(A-1)/2;",
        "J4: -> A; k4;",
        "J5: D -> ; k5*D;",
        "J6: $X -> A; k6*X;",
    ]
    assert [line for line in lines if line.startswith("J")] == expected
    assert {"compartment cell = 1;", "species $X in cell;", "X = 10;",
            "A = 100;", "k3 = 0.0005;"} <= set(lines)


def test_fixed_species_marked_in_every_reaction_and_compartment_named_safely():
    text = "cell: 2 X -> A; k\nA -> $X; k\nX = 5\nA = 0\nk = 0.25"
    exported = to_antimony(parse_model(text))
    assert "compartment cell_ = 1;" in exported
    assert "cell: 2 $X -> A; k*X*(X-1)/2;" in exported
    assert "J1: A -> $X; k*A;" in exported


def test_settings_preserve_original_text_and_ensemble_grid():
    source = SECTION2.read_text() + "# user comment\n"
    settings = json.loads(run_settings(source, t_end=3, dt=np.float32(0.7), n_runs=7, seed=0))
    assert settings.pop("grid") == {"points": 5, "last_time": 4 * float(np.float32(0.7))}
    assert datetime.fromisoformat(settings.pop("timestamp")).tzinfo == timezone.utc
    assert settings == {"app_version": __version__, "mode": "ensemble", "seed": 0,
                        "N": 7, "dt": float(np.float32(0.7)), "T": 3, "model_text": source}


def test_settings_single_run_has_no_grid_and_can_record_zero_duration():
    settings = json.loads(run_settings("-> ; k\nk = 0", t_end=0, seed=11))
    assert settings["mode"] == "single" and settings["N"] == 1
    assert settings["grid"] is None and settings["dt"] is None


@pytest.mark.parametrize("options", [{"seed": None}, {"n_runs": 3}, {"dt": 1},
                                     {"n_runs": 0}, {"t_end": float("nan")}])
def test_settings_reject_inconsistent_controls(options):
    controls = {"t_end": 10, "seed": 437, **options}
    with pytest.raises(ValueError):
        run_settings("-> ; k\nk = 0", **controls)


@pytest.fixture
def tellurium(monkeypatch):
    if find_spec("tellurium") is None:
        pytest.skip("Install requirements-validation.txt")
    # Keep optional reference-library caches local, also when pytest is run directly.
    cache = SECTION2.parents[1] / ".cache"
    for variable, folder in [("XDG_CACHE_HOME", cache), ("MPLCONFIGDIR", cache / "mpl"),
                             ("IPYTHONDIR", cache / "ipython")]:
        monkeypatch.setenv(variable, str(folder))
    import tellurium as te
    return te


def test_section2_export_loads_and_runs_in_tellurium(tellurium):
    reference = tellurium.loada(to_antimony(parse_model(SECTION2.read_text())))
    assert reference.model.getCompartmentIds() == ["cell"]
    assert reference["cell"] == 1
    assert reference.model.getBoundarySpeciesIds() == ["X"]
    np.testing.assert_allclose(reference.getReactionRates(), [5, 0, 2.475, 2, 0, 2])
    series = np.asarray(reference.gillespie(0, 5, 6, ["time", "A", "B", "C", "D", "X"], seed=437))
    np.testing.assert_array_equal(series[:, 0], range(6))
    np.testing.assert_array_equal(series[0, 1:], [100, 50, 0, 0, 10])
    assert np.any(series[:, 1:-1] != series[0, 1:-1])
    assert np.all(series[:, 1:] >= 0) and np.all(series[:, -1] == 10)


def test_tellurium_preserves_counts_and_rates_at_precision_limits(tellurium):
    largest_count = 2**53 - 1
    text = (f"-> {largest_count} A; maximum\nA -> ; tiny\n-> ; precise\n"
            f"A={largest_count}\nmaximum={float_info.max}\ntiny=5e-324\n"
            "precise=1.1234567890123457")
    reference = tellurium.loada(to_antimony(parse_model(text)))
    assert int(reference["A"]) == largest_count
    assert int(reference.getFullStoichiometryMatrix()[0, 0]) == largest_count
    assert reference["maximum"] == float_info.max
    assert reference["tiny"] == 5e-324
    assert reference["precise"] == 1.1234567890123457
