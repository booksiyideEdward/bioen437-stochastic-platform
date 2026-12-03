"""Independent PCG64 runs, regular-grid sample statistics, and overlay storage."""

from dataclasses import dataclass
from numbers import Integral
import secrets

import numpy as np

from .grid import grid_size, make_grid, sample_on_grid
from .model import CompiledModel
from .ssa import Trajectory, simulate


# Leave space for a live SSA trajectory, the Python interpreter and the app.
_ARRAY_BUDGET = 224 * 1024**2
_OVERLAY_BUDGET = 64 * 1024**2


@dataclass
class EnsembleResult:
    species: tuple[str, ...]
    grid: np.ndarray
    mean: np.ndarray
    sd: np.ndarray
    n_runs: int
    seed: int
    kept_runs: tuple[Trajectory, ...]
    final_values: np.ndarray
    samples: np.ndarray | None
    storage_note: str


def resolve_seed(seed=None):
    """Read an integer seed, or choose a reportable seed when the field is blank."""
    if isinstance(seed, str):
        seed = seed.strip()
        if not seed:
            seed = None
        elif seed.isascii() and seed.isdecimal():
            try:
                seed = int(seed)
            except ValueError:
                raise ValueError("This seed is too long. Enter a shorter whole number.") from None
    if seed is None:
        return secrets.randbits(32)
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ValueError("Enter a nonnegative whole number for the seed, or leave it blank.")
    return int(seed)


def run_ensemble(compiled: CompiledModel, t_end, dt, n_runs, seed=None, keep_runs=10,
                 progress=None) -> EnsembleResult:
    """Run N paths to T. An optional callback receives (completed, total).

    A callback can raise to cancel. Only a fully completed ensemble returns
    a result. Sample axes are run, grid time and floating species.
    """
    if isinstance(n_runs, bool) or not isinstance(n_runs, Integral) or n_runs < 2:
        raise ValueError("The number of runs must be a whole number of at least 2.")
    if isinstance(keep_runs, bool) or not isinstance(keep_runs, Integral) or keep_runs < 0:
        raise ValueError("The number of overlays must be a nonnegative whole number.")
    n_runs = int(n_runs)
    seed = resolve_seed(seed)
    points = grid_size(t_end, dt)
    n_species = len(compiled.species)
    cells = points * n_species

    # Count grid/index vectors, working arrays, final counts and seed objects.
    working_bytes = 8 * (2 * points + 8 * cells + n_runs * n_species) + 512 * n_runs
    if working_bytes > _ARRAY_BUDGET:
        raise ValueError("These results exceed the memory budget. Increase the grid spacing "
                         "or reduce the number of runs.")
    if n_runs >= 10_000 and progress is None:
        raise ValueError("For 10,000 or more runs, supply a progress callback or run fewer paths.")
    if progress is not None:
        if not callable(progress):
            raise ValueError("Progress must be a function accepting the completed and total run counts.")
        progress(0, n_runs)

    grid = make_grid(t_end, dt)
    shape = (points, n_species)
    final_values = np.empty((n_runs, n_species), dtype=np.int64)
    samples = None
    storage_note = "Statistics were streamed to fit the memory budget. Individual grid samples were omitted."
    if working_bytes + 8 * n_runs * cells <= _ARRAY_BUDGET:
        samples = np.empty((n_runs, *shape), dtype=np.int64)
        storage_note = "All individual grid samples were retained."

    mean_offset = np.zeros(shape)
    sum_squares = np.zeros(shape)
    kept = []
    overlay_bytes = 0
    children = np.random.SeedSequence(seed).spawn(n_runs)
    for index, child in enumerate(children):
        rng = np.random.Generator(np.random.PCG64(child))
        path = simulate(compiled, t_end, rng)
        sampled = sample_on_grid(path.times, path.counts, grid)
        final_values[index] = path.counts[-1]
        if samples is not None:
            samples[index] = sampled
        if index < keep_runs:
            # Allow for backing-array growth, two array headers and the record.
            payload = path.times.nbytes + path.counts.nbytes
            overlay_bytes += payload + payload // 8 + 1024
            if overlay_bytes > _OVERLAY_BUDGET:
                raise ValueError("Overlay trajectories exceeded the memory budget. "
                                 "The ensemble is incomplete. Try fewer overlays.")
            kept.append(path)
        del path

        # Welford's update across runs. Subtract the first run in integer
        # arithmetic to preserve small differences around large molecule counts.
        if index == 0:
            origin = sampled
        centered = sampled - origin
        delta = centered - mean_offset
        mean_offset += delta / (index + 1)
        sum_squares += delta * (centered - mean_offset)
        if progress is not None:
            progress(index + 1, n_runs)

    mean_offset += origin
    sd = np.sqrt(sum_squares / (n_runs - 1))
    return EnsembleResult(compiled.species, grid, mean_offset, sd, n_runs, seed,
                          tuple(kept), final_values, samples, storage_note)
