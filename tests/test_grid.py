import numpy as np
import pytest

from stochsim.grid import make_grid, sample_on_grid


def test_hand_worked_example():
    grid = make_grid(1, 0.5)
    sampled = sample_on_grid([0, 0.3, 0.9], [5, 6, 4], grid)
    np.testing.assert_array_equal(sampled, [5, 6, 4])


def test_exact_firing_and_multiple_species():
    sampled = sample_on_grid([0, 0.5, 0.6], [[1, 5], [2, 4], [3, 3]], [0.49, 0.5, 1])
    np.testing.assert_array_equal(sampled, [[1, 5], [2, 4], [3, 3]])


def test_grid_can_end_before_end_time():
    np.testing.assert_array_equal(make_grid(5, 2), [0, 2, 4])


def test_decimal_endpoint_uses_multiplied_integer_index():
    grid = make_grid(0.3, 0.1)
    np.testing.assert_array_equal(grid, [0.1 * index for index in range(4)])


@pytest.mark.parametrize(("t_end", "dt"), [
    (0, 1), (1, 0), (1, -0.1), (1, 1.1), (1, float("nan")), (float("inf"), 1),
    (1, True), (1e308, 1e-300), (1, 1e-10),
])
def test_bad_grid_settings_raise_before_allocation(t_end, dt):
    with pytest.raises(ValueError):
        make_grid(t_end, dt)


@pytest.mark.parametrize(("times", "counts", "grid"), [
    ([], [], [0]), ([1], [3], [0]), ([0, 2, 1], [3, 2, 1], [0]),
    ([0, 1], [3], [0]), ([0], [3], [-1]), ([0, float("nan")], [3, 4], [1]),
])
def test_malformed_event_data_cannot_select_silent_wrong_row(times, counts, grid):
    with pytest.raises(ValueError):
        sample_on_grid(times, counts, grid)
