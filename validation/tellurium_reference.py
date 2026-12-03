"""Generate independent V2 and V2b reference ensembles from exported Antimony.

Run with the optional dependencies in requirements-validation.txt. The .npz is
self-contained so the app can read the provenance alongside the sampled paths.
"""

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import json
import os
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "validation" / "reference"
END_TIME = 100
N_RUNS = 500
GRID_SPACING = {"v2": 0.5, "v2b": 1.0}
FIRST_SEED = {
    "exploratory": {"v2": 4372000, "v2b": 4372500},
    "confirmatory": {"v2": 6000000, "v2b": 6100000},
}


def sample_events(events, grid):
    """Take the post-firing state at or immediately before each grid time."""
    times = events[:, 0]
    if (times[0] != 0 or times[-1] < grid[-1] or not np.isfinite(times).all()
            or np.any(np.diff(times) < 0)):
        raise ValueError("The RoadRunner event history did not cover the requested grid.")
    rows = np.searchsorted(times, grid, side="right") - 1
    return events[rows, 1:]


def simulate_reference(te, check, dataset, source):
    dt = GRID_SPACING[check]
    first_seed = FIRST_SEED[dataset][check]
    seeds = list(range(first_seed, first_seed + N_RUNS))
    model = te.loada(source.decode("utf-8"))
    species = list(model.model.getFloatingSpeciesIds())
    selections = ["time", *species]
    grid = dt * np.arange(round(END_TIME / dt) + 1)

    def event_path(seed):
        model.reset()
        events = np.asarray(model.gillespie(0, END_TIME, selections=selections, seed=seed))
        return sample_events(events, grid)

    def native_grid(seed):
        model.reset()
        rows = np.asarray(model.gillespie(0, END_TIME, len(grid), selections, seed=seed))
        if not np.array_equal(rows[:, 0], grid):
            raise ValueError("RoadRunner returned unexpected times in its fixed-grid output.")
        return rows[:, 1:].copy()

    # Record whether native fixed-grid output agrees on the first stream.
    # Stage 2 found discrepancies, so grid every saved path by its event times.
    first = event_path(seeds[0])
    probe = {"seed": seeds[0], "points": len(grid)}
    try:
        mismatches = np.count_nonzero(np.any(native_grid(seeds[0]) != first, axis=1))
        probe["mismatched_points"] = int(mismatches)
    except (RuntimeError, ValueError) as exc:
        probe["native_grid_error"] = str(exc)
    samples = np.empty((N_RUNS, len(grid), len(species)), dtype=np.int64)
    for i, seed in enumerate(seeds):
        counts = first if i == 0 else event_path(seed)
        if (counts.shape != samples.shape[1:] or not np.isfinite(counts).all()
                or np.any(counts < 0) or np.any(counts > 2**53 - 1)
                or not np.equal(counts, np.floor(counts)).all()):
            raise ValueError(f"Invalid molecule counts in {check} reference run {i + 1}.")
        samples[i] = counts

    # If reset repeats a stream, the final distribution collapses to a point.
    if len(set(seeds)) != N_RUNS or not np.all(samples[:, -1].std(axis=0, ddof=1) > 0):
        raise ValueError("Reference runs must have distinct seeds and nonzero final spread.")
    if not np.all(samples[:, 0] == samples[0, 0]):
        raise ValueError("RoadRunner did not reset each run to the same initial counts.")
    metadata = {
        "check": check, "dataset": dataset,
        "date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "tellurium_version": version("tellurium"), "roadrunner_version": version("libroadrunner"),
        "antimony_version": version("antimony"), "numpy_version": np.__version__,
        "model_file": f"{check}.ant", "model_sha256": sha256(source).hexdigest(),
        "n_runs": N_RUNS, "t_end": END_TIME, "dt": dt, "species": species, "seeds": seeds,
        "grid_method": "last event at or before each grid time",
        "fixed_grid_test": probe,
    }
    return grid, samples, metadata


def save_reference(folder, grid, samples, metadata):
    check = metadata["check"]
    species = metadata["species"]
    details = json.dumps(metadata, indent=2, ensure_ascii=False) + "\n"
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(folder / f"{check}.npz", grid=grid, samples=samples,
                        species=np.array(species), metadata=details)
    (folder / f"{check}.json").write_text(details, encoding="utf-8")
    means = samples.mean(axis=0)
    sds = samples.std(axis=0, ddof=1)
    header = ["time"]
    for name in species:
        header.extend([f"{name}_mean", f"{name}_sd"])
    with (folder / f"{check}.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        for t, mean, sd in zip(grid, means, sds, strict=True):
            row = [t]
            for m, s in zip(mean, sd, strict=True):
                row.extend([m, s])
            writer.writerow(row)
    print(f"{check}: wrote {len(samples)} runs, {len(grid)} grid points "
          f"({metadata['grid_method']}) to {folder}")


def configure_cache():
    """Keep the optional validation libraries' caches inside the project."""
    cache = ROOT / ".cache"
    for variable, path in {"XDG_CACHE_HOME": cache, "MPLCONFIGDIR": cache / "mpl",
                           "IPYTHONDIR": cache / "ipython", "JUPYTER_CONFIG_DIR": cache / "jupyter",
                           "JUPYTER_DATA_DIR": cache / "jupyter-data", "TMPDIR": cache / "tmp"}.items():
        path.mkdir(parents=True, exist_ok=True)
        os.environ[variable] = str(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--set", dest="dataset", choices=FIRST_SEED, default="confirmatory",
                        help="Which predetermined blocks of Tellurium seeds to use.")
    parser.add_argument("--output-dir", type=Path,
                        help="Destination. Exploratory replays default to .cache/reference-exploratory.")
    args = parser.parse_args()
    configure_cache()
    import tellurium as te

    exploratory = args.dataset == "exploratory"
    source_dir = REFERENCE / "exploratory" if exploratory else REFERENCE
    destination = args.output_dir or (ROOT / ".cache/reference-exploratory" if exploratory else REFERENCE)
    for check in GRID_SPACING:
        model_path = source_dir / f"{check}.ant"
        source = model_path.read_bytes()
        save_reference(destination, *simulate_reference(te, check, args.dataset, source))
        if destination.resolve() != source_dir.resolve():
            (destination / model_path.name).write_bytes(source)


if __name__ == "__main__":
    main()
