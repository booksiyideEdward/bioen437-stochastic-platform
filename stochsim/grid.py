"""Sample an event history on the regular time grid used by an ensemble."""

import math

import numpy as np

from .model import checked_time


def grid_size(t_end, dt):
    """Check the time settings and count grid points before allocating memory."""
    t_end = checked_time(t_end)
    dt = checked_time(dt, "Grid spacing")
    if dt > t_end:
        raise ValueError("Grid spacing must be at most the end time.")

    # The tolerance includes decimal endpoints such as 0.3 / 0.1.
    intervals = t_end / dt
    if intervals + 1e-9 >= 4_000_000:
        raise ValueError("Use a larger grid spacing to stay within 4 million grid points.")
    points = math.floor(intervals + 1e-9) + 1
    if not math.isfinite(dt * (points - 1)):
        raise ValueError("The last grid time is too large. Reduce the end time.")
    return points


def make_grid(t_end, dt):
    """Return the multiples of dt from zero. The last point can precede t_end."""
    points = grid_size(t_end, dt)
    return float(dt) * np.arange(points, dtype=np.float64)


def sample_on_grid(times, counts, grid):
    """Return the post-firing state at or immediately before each grid time."""
    times, counts, grid = np.asarray(times), np.asarray(counts), np.asarray(grid)
    if times.ndim != 1 or times.size == 0 or times[0] != 0:
        raise ValueError("The firing times must begin with the initial state at time zero.")
    if not np.isfinite(times).all() or np.any(times[1:] < times[:-1]):
        raise ValueError("Firing times must be finite and in time order.")
    if counts.ndim not in (1, 2) or counts.shape[0] != times.size:
        raise ValueError("Provide one row of counts for every recorded time.")
    if grid.ndim != 1 or not np.isfinite(grid).all() or np.any(grid < 0):
        raise ValueError("Grid times must be finite, nonnegative numbers in one dimension.")

    # "right" goes past an event at exactly the grid time. Step back one
    # row to retrieve that event, or the most recent earlier state.
    rows = np.searchsorted(times, grid, side="right") - 1
    return counts[rows]
