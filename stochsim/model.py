"""Named model records and the index tables used by the Gillespie loop."""

from dataclasses import dataclass
from math import isfinite
from numbers import Real

# The specification promises exact counts through the JavaScript safe-integer limit.
MAX_COUNT = 2**53 - 1
Side = tuple[tuple[str, int], ...]


def checked_time(value, label="End time", *, allow_zero=False) -> float:
    """Convert a time control once, so all comparisons use double precision."""
    requirement = "nonnegative" if allow_zero else "positive"
    message = f"{label} must be a finite, {requirement} number."
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(message)
    try:
        result = float(value)
    except OverflowError:
        raise ValueError(message) from None
    if not isfinite(result) or result < 0 or (result == 0 and not (allow_zero and value == 0)):
        raise ValueError(message)
    return result


@dataclass(frozen=True)
class Issue:
    line: int
    symbol: str
    message: str
    hint: str
    text: str  # Original line, including its comment and leading spaces.

    def __str__(self) -> str:
        return f"Line {self.line}: {self.message}\n  {self.text}\n  {self.hint}"


class ModelError(ValueError):
    def __init__(self, issues: list[Issue]):
        self.issues = sorted(issues, key=lambda issue: issue.line)
        super().__init__("\n".join(str(issue) for issue in self.issues))


@dataclass(frozen=True)
class Species:
    name: str
    initial: int
    boundary: bool


@dataclass(frozen=True)
class Reaction:
    name: str
    reactants: Side
    products: Side
    rate: str


@dataclass(frozen=True)
class Model:
    species: tuple[Species, ...]
    reactions: tuple[Reaction, ...]
    rates: dict[str, float]
    warnings: tuple[Issue, ...] = ()


@dataclass(frozen=True)
class CompiledModel:
    species: tuple[str, ...]                        # Floating output columns
    initial: tuple[int, ...]                        # Floating, then fixed
    channels: tuple[tuple[float, int, int], ...]     # k, first index, second index
    updates: tuple[tuple[tuple[int, int], ...], ...] # (index, change) per firing


def compile_model(model: Model) -> CompiledModel:
    """Resolve names once so a simulation can look up counts by integer index."""
    floating = [s for s in model.species if not s.boundary]
    ordered = floating + [s for s in model.species if s.boundary]
    indices = {s.name: i for i, s in enumerate(ordered)}
    channels = []
    updates = []
    for reaction in model.reactions:
        # Each reactant molecule occupies one slot. An unused slot gets -1.
        slots = [indices[name] for name, n in reaction.reactants for _ in range(n)]
        slots.extend([-1] * (2 - len(slots)))
        channels.append((model.rates[reaction.rate], *slots))

        changes = {name: -n for name, n in reaction.reactants}
        for name, n in reaction.products:
            changes[name] = changes.get(name, 0) + n
        updates.append(tuple((indices[name], change) for name, change in changes.items()
                             if change and indices[name] < len(floating)))

    return CompiledModel(tuple(s.name for s in floating),
                         tuple(s.initial for s in ordered), tuple(channels), tuple(updates))
