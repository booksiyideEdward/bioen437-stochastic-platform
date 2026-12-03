"""Cross-check the exported rate laws against the platform at fixed random states."""

from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stochsim.export import to_antimony
from stochsim.model import compile_model
from stochsim.parser import parse_model
from stochsim.ssa import propensities
from validation.tellurium_reference import REFERENCE, configure_cache


SEED = 7201
STATES = 200
TOLERANCE = 1e-12


def compare_rates(te, check, model_name, rng):
    model = parse_model((ROOT / "examples" / f"{model_name}.txt").read_text(encoding="utf-8"))
    compiled = compile_model(model)
    exported = (REFERENCE / f"{check}.ant").read_bytes()
    if exported != to_antimony(model).encode("utf-8"):
        raise ValueError(f"The saved {check} Antimony differs from the current export.")
    r = te.loada(exported.decode("utf-8"))
    reaction_ids = [reaction.name for reaction in model.reactions]
    if list(r.model.getReactionIds()) != reaction_ids:
        raise ValueError(f"The reaction order in the {check} export changed.")

    # A compiled state lists all floating species first, followed by fixed species.
    species = list(compiled.species) + [s.name for s in model.species if s.boundary]
    maximum = 0.0
    zero_rates = 0
    exact_zeros_match = True
    for state in rng.integers(0, 300, size=(STATES, len(species))).tolist():
        for name, count in zip(species, state, strict=True):
            r.setValue(name, float(count))
        reference = np.asarray(r.model.getReactionRates())
        platform = np.asarray(propensities(compiled, state))
        if not np.isfinite(reference).all():
            raise ValueError(f"RoadRunner returned a non-finite rate for {check}.")
        zero = reference == 0
        zero_rates += int(np.count_nonzero(zero))
        exact_zeros_match &= np.array_equal(zero, platform == 0)
        if np.any(~zero):
            differences = np.abs(platform[~zero] - reference[~zero]) / np.abs(reference[~zero])
            maximum = max(maximum, float(differences.max()))
    return {
        "model_sha256": sha256(exported).hexdigest(), "reaction_ids": reaction_ids,
        "max_relative_difference": maximum, "zero_rates_compared": zero_rates,
        "exact_zeros_match": exact_zeros_match, "passed": exact_zeros_match and maximum <= TOLERANCE,
    }


def main():
    configure_cache()
    import tellurium as te

    rng = np.random.default_rng(SEED)
    models = {name: compare_rates(te, name, model, rng)
              for name, model in (("v2", "v2_chain"), ("v2b", "section2_example"))}
    result = {
        "passed": all(item["passed"] for item in models.values()),
        "seed": SEED, "states_per_model": STATES, "count_range": [0, 299],
        "relative_tolerance": TOLERANCE, "tellurium_version": version("tellurium"),
        "roadrunner_version": version("libroadrunner"), "models": models,
    }
    path = REFERENCE / "propensity_check.json"
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for name, item in models.items():
        print(f"{name.upper()} {'PASS' if item['passed'] else 'FAIL'}: "
              f"maximum relative difference {item['max_relative_difference']:.6g}, "
              f"{item['zero_rates_compared']} zero rates, exact zeros match = {item['exact_zeros_match']}")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
