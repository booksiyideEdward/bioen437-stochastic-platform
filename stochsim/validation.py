"""Course validation checks shared by the browser and the report generator."""

from dataclasses import dataclass, replace
from hashlib import sha256
import json
import math
from pathlib import Path
from time import perf_counter
from zipfile import BadZipFile, ZipFile
import zlib

import numpy as np
from matplotlib.figure import Figure

from . import plotting
from .ensemble import run_ensemble
from .export import to_antimony, trajectory_csv
from .grid import make_grid
from .model import MAX_COUNT, ModelError, compile_model
from .parser import parse_model
from .permutation import permutation_test
from .ssa import simulate


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
REFERENCE = ROOT / "validation" / "reference"
CHECK_NAMES = ("v1", "v2", "v2b", "v3", "parser")
COMPARISONS = {"v2": ("v2_chain", 0.5), "v2b": ("section2_example", 1.0)}
# Master seed, pointwise SD bootstrap seed, whole-run permutation seed.
CONFIRMATORY = {"v2": (20261204, 7101, 7001), "v2b": (20261205, 7102, 7002)}
EXPLORATORY = {"v2": (438, 4370, 7011), "v2b": (439, 4371, 7012)}
N_REFERENCE = 500
BOOTSTRAPS = 1000
# Historical pointwise thresholds, retained for the archived experiment.
OLD_RULE = {"minimum_fraction_within_two": 0.90, "max_abs_mean_z": 0.5, "pointwise_limit": 2}


@dataclass
class ValidationResult:
    summary: dict
    figure: Figure
    lines: list[str]


def _model(name):
    return parse_model((EXAMPLES / f"{name}.txt").read_text(encoding="utf-8"))


def _v1(progress):
    model = _model("v1_birth_death")
    compiled = compile_model(model)
    n, seed, dt = 1000, 437, 1.0
    cases, histograms, lines = [], [], []
    for index, end in enumerate((100, 200)):
        def update(done, total):
            progress(index * total + done, 2 * total)

        started = perf_counter()
        ensemble = run_ensemble(compiled, end, dt, n, seed, keep_runs=0,
                                progress=update if progress else None)
        runtime = perf_counter() - started
        final = ensemble.final_values[:, 0]
        mean = float(final.mean())
        variance = float(final.var(ddof=1))
        ratio = variance / mean
        # Large-N standard error of the dispersion ratio under a Poisson model.
        half_width = 1.96 * math.sqrt(2 / (n - 1))
        lo, hi = ratio - half_width, ratio + half_width
        ks, kd = model.rates["ks"], model.rates["kd"]
        expected = (ks / kd) * (1 - math.exp(-kd * end))
        cases.append({
            "T": end, "mean": mean, "sample_variance": variance,
            "variance_mean_ratio": ratio, "ci95": [lo, hi],
            "percent_difference_from_one": 100 * abs(ratio - 1),
            "poisson_lambda": expected, "runtime_seconds": runtime, "passed": lo <= 1 <= hi,
        })
        histograms.append((end, final, expected))
        lines.append(f"T = {end} · Mean {mean:.3f}, sample variance {variance:.3f}, "
                     f"ratio {ratio:.4f} (95% CI {lo:.4f}–{hi:.4f}), "
                     f"{100 * abs(ratio - 1):.2f}% from 1. Simulation took {runtime:.2f} s.")
    return ValidationResult({
        "passed": all(case["passed"] for case in cases), "N": n, "seed": seed, "dt": dt,
        "ci_method": "Poisson normal approximation, ratio ± 1.96 × sqrt(2/(N−1))",
        "cases": cases,
    }, plotting.plot_v1(histograms), lines)


def _read_reference(name, source, model, *, load_samples):
    """Read a generated NPZ (path or upload) and verify its identity before comparison."""
    _, dt = COMPARISONS[name]
    compiled = compile_model(model)
    species = compiled.species
    expected_grid = make_grid(100, dt)
    if source is None:
        source = REFERENCE / f"{name}.npz"
    try:
        if hasattr(source, "seek"):
            source.seek(0)
        # Both 500-run reference cubes fit in 2 MiB as 64-bit integers.
        with ZipFile(source) as archive:
            if sum(entry.file_size for entry in archive.infolist()) > 4 * 1024**2:
                raise ValueError("Reference data exceed the size of the specified experiment.")
        if hasattr(source, "seek"):
            source.seek(0)
        with np.load(source, allow_pickle=False) as bundle:
            meta = json.loads(bundle["metadata"].item())
            expected = {
                "check": name, "n_runs": N_REFERENCE, "t_end": 100, "dt": dt,
                "species": list(species),
                "model_sha256": sha256(to_antimony(model).encode("utf-8")).hexdigest(),
            }
            if not isinstance(meta, dict) or any(meta.get(k) != v for k, v in expected.items()):
                raise ValueError("The model, settings or species differ from this check.")
            if not all(isinstance(meta.get(k), str) and meta[k].strip() for k in
                       ("date", "tellurium_version", "roadrunner_version", "grid_method")):
                raise ValueError("The date, software versions or grid method are missing.")
            seeds = meta.get("seeds")
            if (not isinstance(seeds, list) or len(seeds) != N_REFERENCE
                    or not all(type(seed) is int and seed >= 0 for seed in seeds)
                    or len(set(seeds)) != N_REFERENCE):
                raise ValueError("The metadata must record 500 distinct integer seeds.")
            if not np.array_equal(bundle["grid"], expected_grid):
                raise ValueError("The grid times differ from this check.")
            if not np.array_equal(bundle["species"], species):
                raise ValueError("The order of species differs from this check.")
            if not load_samples:
                return meta, None
            samples = bundle["samples"]
        if samples.shape != (N_REFERENCE, len(expected_grid), len(species)):
            raise ValueError("The sample array has the wrong number of runs, times or species.")
        if samples.dtype.kind not in "iu" or samples.min() < 0 or samples.max() > MAX_COUNT:
            raise ValueError("Reference samples must be nonnegative, exact molecule counts.")
        if not np.all(samples[:, 0, :] == compiled.initial[:len(species)]):
            raise ValueError("The initial molecule counts differ from this check.")
        if not np.any(np.ptp(samples, axis=0) > 0, axis=0).all():
            raise ValueError("Each species must vary across the reference runs.")
        return meta, samples
    except (OSError, KeyError, AttributeError, TypeError, ValueError, EOFError,
            BadZipFile, RuntimeError, OverflowError, zlib.error) as exc:
        raise ValueError(f"Could not use the {name.upper()} reference. Choose the NPZ made by "
                         f"tellurium_reference.py for this check. {exc}") from None


def reference_info(name, reference=None):
    """Return the provenance embedded in a bundled or uploaded comparison file."""
    filename, *_ = COMPARISONS[name]
    metadata, _ = _read_reference(name, reference, _model(filename), load_samples=False)
    return metadata


def _bootstrap_curves(samples, rng, n_resamples, progress=None):
    """Bootstrap means and SDs by resampling independent, complete runs."""
    n = len(samples)
    means = np.empty((n_resamples, *samples.shape[1:]))
    sds = np.empty_like(means)
    for b in range(n_resamples):
        # Draw run numbers once. Use those same trajectories for every time and species.
        indices = rng.integers(n, size=n)
        paths = samples[indices]
        means[b] = paths.mean(axis=0)
        sds[b] = paths.std(axis=0, ddof=1)
        if progress is not None:
            progress(b + 1)
    return means, sds


def _z_scores(difference, se):
    """Drop the common, deterministic initial state before standardizing."""
    difference, se = difference[1:], se[1:]
    return np.divide(difference, se, out=np.full(difference.shape, np.nan), where=se > 0)


def _z_summary(values):
    # An undefined z at a positive time cannot count as evidence of agreement.
    finite = values[np.isfinite(values)]
    inside = int(np.count_nonzero(np.abs(finite) <= OLD_RULE["pointwise_limit"]))
    fraction = inside / len(values)
    mean = float(finite.mean()) if len(finite) else None
    return {
        "points": len(values), "defined": len(finite), "within_two": inside,
        "fraction_within_two": fraction,
        "max_abs_z": float(np.max(np.abs(finite))) if len(finite) else None,
        "mean_z": mean,
        "passed": (len(finite) == len(values) and fraction >= OLD_RULE["minimum_fraction_within_two"]
                   and abs(mean) < OLD_RULE["max_abs_mean_z"]),
    }


def _bootstrap_diagnostic(curve_differences, se):
    """How much could coverage and mean z vary just from sampling whole paths?"""
    # Center the independent resamples' differences at zero at each time.
    # This estimates sampling variation around agreement, preserving correlations over time.
    if not (se > 0).all():
        return None
    curves = (curve_differences - curve_differences.mean(axis=0)) / se
    return {
        "mean_z_95pct_range": np.quantile(curves.mean(axis=1), [0.025, 0.975]).tolist(),
        "coverage_95pct_range": np.quantile((np.abs(curves) <= 2).mean(axis=1), [0.025, 0.975]).tolist(),
    }


def _v2(name, reference, progress, *, exploratory=False):
    filename, dt = COMPARISONS[name]
    seed, bootstrap_seed, permutation_seed = (EXPLORATORY if exploratory else CONFIRMATORY)[name]
    model = _model(filename)
    meta, ref = _read_reference(name, reference, model, load_samples=True)
    n, end = N_REFERENCE, 100
    total = n + 2 * BOOTSTRAPS

    def update(done, _):
        progress(done, total)

    platform = run_ensemble(compile_model(model), end, dt, n, seed, keep_runs=0,
                            progress=update if progress else None)
    ref_mean, ref_sd = ref.mean(axis=0), ref.std(axis=0, ddof=1)
    mean_se = np.sqrt(platform.sd**2 / n + ref_sd**2 / len(ref))
    z_mean = _z_scores(platform.mean - ref_mean, mean_se)

    rng = np.random.Generator(np.random.PCG64(bootstrap_seed))
    # The two independent bootstraps draw fresh run indices from the same stream.
    means1, sds1 = _bootstrap_curves(platform.samples, rng, BOOTSTRAPS,
                                    (lambda b: progress(n + b, total)) if progress else None)
    means2, sds2 = _bootstrap_curves(ref, rng, BOOTSTRAPS,
                                    (lambda b: progress(n + BOOTSTRAPS + b, total)) if progress else None)
    sd_se = np.hypot(sds1.std(axis=0, ddof=1), sds2.std(axis=0, ddof=1))
    z_sd = _z_scores(platform.sd - ref_sd, sd_se)
    statistics = {}
    diagnostic = {"centered_bootstrap": {}}
    for column, species in enumerate(platform.species):
        statistics[species] = {}
        diagnostic["centered_bootstrap"][species] = {}
        for metric, values, se, boot1, boot2 in (
            ("mean", z_mean, mean_se, means1, means2), ("sd", z_sd, sd_se, sds1, sds2)
        ):
            s = _z_summary(values[:, column])
            if not exploratory:
                del s["passed"]  # The old cutoff applies only to the archived experiment.
            statistics[species][metric] = s
            diagnostic["centered_bootstrap"][species][metric] = _bootstrap_diagnostic(
                boot1[:, 1:, column] - boot2[:, 1:, column], se[1:, column])
    if name == "v2":
        # Births arrive as a Poisson process. At time T each surviving molecule
        # is in A or B, giving Poisson counts in each with SD = sqrt(mean).
        ks, k1, k2 = (model.rates[k] for k in ("ks", "k1", "k2"))
        surv1, surv2 = math.exp(-k1 * end), math.exp(-k2 * end)
        theory = [ks * (1 - surv1) / k1, ks * ((1 - surv2) / k2 - (surv2 - surv1) / (k1 - k2))]
        diagnostic["terminal_poisson"] = {
            "species": list(platform.species), "exact_mean": theory, "exact_sd": np.sqrt(theory).tolist(),
            "platform_mean": platform.mean[-1].tolist(), "platform_sd": platform.sd[-1].tolist(),
            "reference_mean": ref_mean[-1].tolist(), "reference_sd": ref_sd[-1].tolist(),
        }
    else:
        b, c = platform.species.index("B"), platform.species.index("C")
        initial_total = sum(s.initial for s in model.species if s.name in ("B", "C"))
        diagnostic["b_plus_c_conservation"] = {
            "initial_total": initial_total,
            "all_platform_samples": bool(np.all(platform.samples[:, :, b] + platform.samples[:, :, c] == initial_total)),
            "all_reference_samples": bool(np.all(ref[:, :, b] + ref[:, :, c] == initial_total)),
        }
    permutation = permutation_test(platform.samples, ref, platform.grid, platform.species,
                                   permutation_seed, audit_old_rule=exploratory)
    summary = {
        "passed": permutation["passed"], "N": n, "T": end, "dt": dt,
        "seed": seed, "bootstrap_seed": bootstrap_seed, "bootstrap_resamples_per_simulator": BOOTSTRAPS,
        "criterion": "Both whole-run permutation p-values (M and S) must be at least 0.01.",
        "reference": {k: meta[k] for k in ("model_sha256", "date", "tellurium_version",
                                           "roadrunner_version", "grid_method", "n_runs")},
        "species": statistics, "permutation": permutation, "diagnostics": diagnostic,
    }
    summary["reference"]["seed_range"] = [min(meta["seeds"]), max(meta["seeds"])]
    if exploratory:
        summary["old_rule"] = OLD_RULE.copy()
        summary["old_rule_passed"] = all(s["passed"] for pair in statistics.values() for s in pair.values())
    lines = []
    for label in ("M", "S"):
        peak = permutation[label]
        lines.append(f"{label} = {peak['observed']:.4f} at t = {peak['time']:g}, "
                     f"species {peak['species']}; p = {peak['p_value']:.4f}, "
                     f"shuffled 95th percentile {peak['null_q95']:.4f}.")
    figure = plotting.plot_v2(platform.grid, platform.species, platform.mean, platform.sd,
                              ref_mean, ref_sd, z_mean, z_sd)
    return ValidationResult(summary, figure, lines)


def exploratory_comparison(name):
    """Replay the archived experiment, including its original pointwise decisions."""
    reference = REFERENCE / "exploratory" / f"{name}.npz"
    return _v2(name, reference, None, exploratory=True).summary


def negative_controls():
    """Detect two known rate errors against the *unmodified* confirmatory reference."""
    name = "v2b"
    filename, dt = COMPARISONS[name]
    seed = CONFIRMATORY[name][0]
    model = _model(filename)
    _, ref = _read_reference(name, None, model, load_samples=True)
    cases = {}
    for parameter, value, shuffle_seed in (("k3", 0.001, 7003), ("k1", 0.0011, 7004)):
        perturbed = replace(model, rates={**model.rates, parameter: value})
        platform = run_ensemble(compile_model(perturbed), 100, dt, N_REFERENCE, seed, keep_runs=0)
        test = permutation_test(platform.samples, ref, platform.grid, platform.species, shuffle_seed)
        cases[parameter] = {
            "original": model.rates[parameter], "perturbed": value, "permutation": test,
            "passed": test["M"]["p_value"] < test["alpha"],
        }
    return {"passed": all(case["passed"] for case in cases.values()), "cases": cases,
            "reference": name, "N": N_REFERENCE, "T": 100, "dt": dt, "seed": seed,
            "criterion": "Each deliberately perturbed model must give p_M < 0.01."}


def _v3():
    compiled = compile_model(_model("section2_example"))
    seeds, end, n, dt = [440, 440, 441], 20, 20, 1
    runs = [simulate(compiled, end, np.random.Generator(np.random.PCG64(seed))) for seed in seeds]
    hashes = [sha256(trajectory_csv(run).encode("utf-8")).hexdigest() for run in runs]
    first, repeat, different = runs
    ens1, ens2 = [run_ensemble(compiled, end, dt, n, seeds[0], keep_runs=0) for _ in range(2)]
    checks = {
        "same_times": np.array_equal(first.times, repeat.times),
        "same_counts": np.array_equal(first.counts, repeat.counts),
        "same_csv_hash": hashes[0] == hashes[1],
        "different_trajectory": not (np.array_equal(first.times, different.times)
                                     and np.array_equal(first.counts, different.counts)),
        "different_csv_hash": hashes[0] != hashes[2],
        "same_ensemble_mean": np.array_equal(ens1.mean, ens2.mean),
        "same_ensemble_sd": np.array_equal(ens1.sd, ens2.sd),
    }
    labels = ["Repeated event times match", "Repeated counts match", "Repeated CSV hashes match",
              "New seed changes trajectory", "New seed changes CSV hash",
              "Repeated ensemble means match", "Repeated ensemble SDs match"]
    lines = [f"{label} · {'yes' if val else 'no'}" for label, val in zip(labels, checks.values())]
    for i, (seed, digest) in enumerate(zip(seeds, hashes), 1):
        lines.append(f"Run {i} · seed {seed} · CSV SHA-256 {digest}")
    return ValidationResult({
        "passed": all(checks.values()), "T": end, "N": n, "dt": dt, "seeds": seeds,
        "trajectory_csv_sha256": hashes, "checks": checks,
    }, plotting.plot_v3(runs, seeds, end), lines)


def _parser():
    cases = [
        ("section2_example", "Section 2 example", None, None),
        ("broken_missing_parameter", "Missing parameter", 2, "kd"),
        ("broken_negative_count", "Negative count", 3, "A"),
        ("broken_three_reactants", "Three reactants", 1, "A + B + C"),
    ]
    results, rows = [], []
    for filename, label, line, symbol in cases:
        issues = []
        try:
            _model(filename)
        except ModelError as exc:
            issues = [{"line": i.line, "symbol": i.symbol, "message": i.message} for i in exc.issues]
        observed = [(i["line"], i["symbol"]) for i in issues]
        passed = observed == ([(line, symbol)] if line is not None else [])
        detail = ", ".join(f"Line {n} ({s})" for n, s in observed) if issues else "Accepted"
        rows.append((label, passed, detail))
        results.append({"example": filename, "expected_line": line, "expected_symbol": symbol,
                        "issues": issues, "passed": passed})
    return ValidationResult({
        "passed": all(row[1] for row in rows), "cases": results,
    }, plotting.plot_parser(rows),
        [f"{label} · {detail} · {'PASS' if passed else 'FAIL'}" for label, passed, detail in rows])


def run_check(name, reference=None, progress=None) -> ValidationResult:
    """Run a fixed experiment live; V2/V2b accept a generated reference NPZ upload."""
    if name in COMPARISONS:
        return _v2(name, reference, progress)
    if name == "v1":
        return _v1(progress)
    if name == "v3":
        return _v3()
    if name == "parser":
        return _parser()
    raise ValueError(f"Choose one of {', '.join(CHECK_NAMES)}.")
