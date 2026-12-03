"""Text downloads for the reaction model and completed simulation results."""

import csv
from datetime import datetime, timezone
from io import StringIO
import json
import math
from numbers import Integral
from sys import float_info

from . import __version__
from .ensemble import EnsembleResult
from .grid import grid_size
from .model import Model, Reaction, Side, checked_time
from .ssa import Trajectory


def trajectory_csv(trajectory: Trajectory) -> str:
    """Write time zero and every post-firing state at its recorded time."""
    output = StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(("time", *trajectory.species))
    for time, counts in zip(trajectory.times, trajectory.counts, strict=True):
        writer.writerow((repr(float(time)), *counts))
    return output.getvalue()


def ensemble_csv(result: EnsembleResult) -> str:
    """Write one row per grid point, with (mean, sample SD) per species."""
    output = StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    header = ["time"]
    for name in result.species:
        header.extend([f"{name}_mean", f"{name}_sd"])
    writer.writerow(header)
    for time, means, sds in zip(result.grid, result.mean, result.sd, strict=True):
        row = [repr(float(time))]
        for mean, sd in zip(means, sds, strict=True):
            row.extend([repr(float(mean)), repr(float(sd))])
        writer.writerow(row)
    return output.getvalue()


def propensity_formula(reaction: Reaction) -> str:
    """Spell out the molecular combinations available to one reaction."""
    factors = [reaction.rate]
    for name, coefficient in reaction.reactants:
        factors.append(name)
        if coefficient == 2:
            factors.append(f"({name}-1)/2")
    return "*".join(factors)


def _exact_integer_expression(count: int) -> str:
    """Keep every literal in this Antimony expression small enough to be exact."""
    high, low = divmod(count, 100_000_000)
    return f"{high}*100000000 + {low}" if high else str(low)


def _rate_text(rate: float) -> str:
    if rate == 0 or (rate >= float_info.min and float(format(rate, ".15g")) == rate):
        return repr(rate)
    # Every double is an integer multiple of its last-place bit. Writing that
    # power of two explicitly also protects subnormal rates in Antimony's lexer.
    unit = math.ulp(rate)
    units = int(rate / unit)
    exponent = math.frexp(unit)[1] - 1
    mantissa = _exact_integer_expression(units)
    return f"({mantissa}) * 2^({exponent})"


def _side_text(terms: Side, fixed: set[str]) -> str:
    parts = []
    for name, coefficient in terms:
        species = f"${name}" if name in fixed else name
        # Stoichiometries take numeric coefficients. Repeated products sum.
        coefficients = (coefficient,)
        if float(format(coefficient, ".15g")) != coefficient:
            low = coefficient % 100_000_000
            coefficients = (coefficient - low, low)
        for n in coefficients:
            parts.append(species if n == 1 else f"{n} {species}")
    return " + ".join(parts)


def to_antimony(model: Model) -> str:
    """Export explicit stochastic rate laws in a constant unit-volume compartment."""
    fixed = {s.name for s in model.species if s.boundary}
    used = {s.name for s in model.species} | set(model.rates) | {r.name for r in model.reactions}
    compartment = "cell"
    while compartment in used:
        compartment += "_"

    lines = [f"compartment {compartment} = 1;"]
    for species in model.species:
        name = f"${species.name}" if species.boundary else species.name
        lines.append(f"species {name} in {compartment};")
    lines.append("")
    for reaction in model.reactions:
        left = _side_text(reaction.reactants, fixed)
        right = _side_text(reaction.products, fixed)
        equation = f"{left} -> {right}".lstrip()
        lines.append(f"{reaction.name}: {equation}; {propensity_formula(reaction)};")
    lines.append("")
    for species in model.species:
        amount = str(species.initial)
        if float(format(species.initial, ".15g")) != species.initial:
            amount = _exact_integer_expression(species.initial)
        lines.append(f"{species.name} = {amount};")
    for name, value in model.rates.items():
        lines.append(f"{name} = {_rate_text(value)};")
    return "\n".join(lines) + "\n"


def run_settings(model_text: str, *, t_end: float, seed: int, n_runs: int = 1,
                 dt: float | None = None) -> str:
    """Serialize the settings used, including the actual seed and UTC export time."""
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ValueError("Supply the nonnegative integer seed used for this run.")
    if isinstance(n_runs, bool) or not isinstance(n_runs, Integral) or n_runs < 1:
        raise ValueError("The number of runs must be a positive integer.")
    t_end = checked_time(t_end, allow_zero=True)
    grid = None
    if n_runs > 1:
        if dt is None:
            raise ValueError("Supply the grid spacing used for this ensemble.")
        points = grid_size(t_end, dt)
        grid = {"points": points, "last_time": float(dt) * (points - 1)}
    elif dt is not None:
        raise ValueError("Use a grid spacing only for an ensemble.")

    settings = {
        "app_version": __version__,
        "mode": "single" if n_runs == 1 else "ensemble",
        "seed": int(seed), "N": int(n_runs), "dt": None if dt is None else float(dt),
        "T": float(t_end),
        "grid": grid, "model_text": model_text,
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    return json.dumps(settings, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
