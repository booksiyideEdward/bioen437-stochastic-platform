import numpy as np

from stochsim import compile_model, parse_model, run_ensemble
from stochsim.plotting import ensemble_figure, figure_png, single_figure
from stochsim.ssa import Trajectory


def test_steps_hold_through_end_without_adding_a_firing():
    run = Trajectory(np.array([0, 0.4]), np.array([[4, 1], [3, 2]]),
                     ("A", "B"), "end time reached")
    full = single_figure(run, 1, ["A", "B"])
    only_b = single_figure(run, 1, ["B"])
    line, = only_b.axes[0].lines
    assert line.get_color() == full.axes[0].lines[1].get_color()
    assert line.get_drawstyle() == "steps-post"
    np.testing.assert_array_equal(line.get_xdata(), [0, 0.4, 1])
    np.testing.assert_array_equal(line.get_ydata(), [1, 2, 2])
    np.testing.assert_array_equal(run.times, [0, 0.4])
    assert figure_png(only_b).startswith(b"\x89PNG")


def test_overlay_reaches_end_while_mean_ends_at_last_grid_time():
    model = compile_model(parse_model("-> A; k\nk=1\nA=0"))
    ensemble = run_ensemble(model, 5, 2, 3, seed=14, keep_runs=1)
    axis = ensemble_figure(ensemble, 5, ["A"]).axes[0]
    overlay, mean = axis.lines
    assert overlay.get_drawstyle() == "steps-post" and overlay.get_xdata()[-1] == 5
    np.testing.assert_array_equal(mean.get_xdata(), [0, 2, 4])
    np.testing.assert_array_equal(mean.get_ydata(), ensemble.mean[:, 0])
    assert len(axis.collections) == 1
