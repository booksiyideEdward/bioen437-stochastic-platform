"""One Gillespie direct-method trajectory, with molecule counts after each firing."""

from array import array
from dataclasses import dataclass
from math import isfinite, log
from numbers import Integral

import numpy as np

from .model import MAX_COUNT, CompiledModel, checked_time


TRAJECTORY_BYTE_LIMIT = 64 * 1024**2


class SimulationError(ValueError):
    """The run cannot be completed with the given model or limits."""


@dataclass
class Trajectory:
    times: np.ndarray
    counts: np.ndarray  # Rows follow times, columns follow the floating species.
    species: tuple[str, ...]
    stop_reason: str


def propensities(compiled, state):
    """Multiply each rate constant by its number of possible reactant combinations."""
    values = []
    for rate, first, second in compiled.channels:
        if first == -1:  # Synthesis
            combinations = 1
        elif second == -1:
            combinations = state[first]
        elif first == second:  # Unordered pairs of the same molecule type
            count = state[first]
            combinations = count * (count - 1) // 2
        else:
            combinations = state[first] * state[second]
        value = rate * combinations
        if not isfinite(value) or value < 0:
            raise SimulationError("A reaction has a negative or non-finite propensity. Check its rate and counts.")
        values.append(value)
    return values


def simulate(compiled: CompiledModel, t_end: float, rng, max_firings=2_000_000) -> Trajectory:
    """Record every firing at or before t_end.

    Propensities 2 and 3 give a0 = 5. With u1 = exp(-1), tau = 0.2.
    With u2 = 0.6, the threshold is 3, so reaction 2 fires.
    """
    t_end = checked_time(t_end, allow_zero=True)
    if isinstance(max_firings, bool) or not isinstance(max_firings, Integral) or max_firings < 0:
        raise ValueError("The firing limit must be a non-negative integer.")

    state = list(compiled.initial)  # Fixed species follow the floating species.
    n_floating = len(compiled.species)
    row_limit = TRAJECTORY_BYTE_LIMIT // (8 * (1 + n_floating))
    if row_limit < 1:
        raise SimulationError("The initial state alone exceeds the trajectory memory limit.")
    time = 0.0
    times = array("d", [time])
    counts = array("q", state[:n_floating])
    stop_reason = "end time reached"

    while time < t_end:
        values = propensities(compiled, state)
        total = sum(values)
        if not isfinite(total):
            raise SimulationError(f"The total propensity exceeds the numeric range at time {time:g}.")
        if total == 0:
            stop_reason = "no reaction possible"
            break

        # Draw the wait, then the choice. Redraw an exact endpoint to avoid a zero wait.
        u1 = 1.0 - rng.random()
        while u1 == 1.0:
            u1 = 1.0 - rng.random()
        u2 = rng.random()
        tau = -log(u1) / total
        next_time = time + tau
        if next_time > t_end:
            break
        if next_time <= time:
            raise SimulationError(f"The next firing is too close to distinguish at time {time:g}.")
        if len(times) - 1 >= max_firings:
            raise SimulationError(f"Reached the limit of {max_firings} firings at time {time:g}. Try a shorter run.")
        if len(times) >= row_limit:
            raise SimulationError(f"Trajectory memory limit reached at time {time:g}. Try a shorter run.")

        threshold = u2 * total
        cumulative = 0.0
        for index, value in enumerate(values):
            if value > 0:
                selected = index  # Last positive reaction also handles a rounded-up threshold.
                cumulative += value
                if cumulative > threshold:
                    break

        # Compiled updates touch only floating species. Check each changed count.
        for index, change in compiled.updates[selected]:
            state[index] += change
            if state[index] < 0:
                raise SimulationError(f"Firing would give {compiled.species[index]} a negative count at time {next_time:g}.")
            if state[index] > MAX_COUNT:
                raise SimulationError(f"Count of {compiled.species[index]} exceeds {MAX_COUNT} at time {next_time:g}.")
        time = next_time
        times.append(time)
        counts.extend(state[:n_floating])

    # The NumPy views retain the packed buffers, so long runs need no second copy.
    rows = np.frombuffer(counts, dtype=np.int64).reshape(len(times), n_floating)
    return Trajectory(np.frombuffer(times, dtype=np.float64), rows, compiled.species, stop_reason)
