"""Build the offline interactive walkthrough from the real source code and results.

Every code panel is cut from the files in stochsim/ by anchor text, so the page
shows the current lines with their real line numbers. Every number marked as
platform data is recomputed here with the platform's own functions and checked
against report/validation_summary.json before the page is written.

    .venv/bin/python walkthrough/build.py            # write walkthrough/index.html
    .venv/bin/python walkthrough/build.py --check    # fail if the page is out of date
"""

import argparse
import base64
from dataclasses import replace
import html
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from stochsim import __version__  # noqa: E402
from stochsim.ensemble import run_ensemble  # noqa: E402
from stochsim.grid import make_grid, sample_on_grid  # noqa: E402
from stochsim.model import compile_model  # noqa: E402
from stochsim.parser import parse_model  # noqa: E402
from stochsim.permutation import permutation_test  # noqa: E402
from stochsim.ssa import propensities, simulate  # noqa: E402
from stochsim.validation import (  # noqa: E402
    BOOTSTRAPS, COMPARISONS, CONFIRMATORY, N_REFERENCE, _bootstrap_curves, _read_reference, _z_scores,
)

SRC = HERE / "src"
OUTPUT = HERE / "index.html"
SUMMARY = ROOT / "report" / "validation_summary.json"
SCRIPTS = ("core.js", "m1_propensity.js", "m2_gillespie.js", "m3_grid.js",
           "m4_poisson.js", "m5_bootstrap.js", "m6_permutation.js")

# Code panels: file, first line, last line. A mark or fold item is either one
# line (text it contains) or an inclusive (first, last) pair. Each text must
# identify exactly one line, searching forward from the snippet start.
SNIPPETS = {
    "propensities": ("stochsim/ssa.py", "def propensities(compiled, state):", "    return values", {
        "loop": ["for rate, first, second in compiled.channels:"],
        "synthesis": [("if first == -1:", "combinations = 1")],
        "first": [("elif second == -1:", "combinations = state[first]")],
        "homo": [("elif first == second:", "combinations = count * (count - 1) // 2")],
        "hetero": [("        else:", "combinations = state[first] * state[second]")],
        "value": ["value = rate * combinations", "values.append(value)"],
        "branches": [("if first == -1:", "combinations = state[first] * state[second]")],
    }, []),
    "simulate": ("stochsim/ssa.py", "def simulate(compiled: CompiledModel", "    return Trajectory(", {
        "docstring": [("Record every firing at or before t_end.", "so reaction 2 fires.")],
        "init": [("state = list(compiled.initial)", 'stop_reason = "end time reached"')],
        "loop": ["while time < t_end:"],
        "props": ["values = propensities(compiled, state)", "total = sum(values)"],
        "total": ["total = sum(values)", ("if total == 0:", "            break")],
        "draw": [("# Draw the wait, then the choice.", "u2 = rng.random()")],
        "tau": ["tau = -log(u1) / total", "next_time = time + tau", ("if next_time > t_end:", "            break")],
        "stop": ["while time < t_end:", ("if next_time > t_end:", "            break")],
        "select": [("threshold = u2 * total", "                    break")],
        "update": [("for index, change in compiled.updates[selected]:", "state[index] += change")],
        "record": [("time = next_time", "counts.extend(state[:n_floating])")],
    }, [
        (("t_end = checked_time(t_end, allow_zero=True)", "The firing limit must be"), "argument checks"),
        (("row_limit = TRAJECTORY_BYTE_LIMIT", "The initial state alone exceeds"), "history memory limit"),
        (("if not isfinite(total):", "The total propensity exceeds"), "overflow guard"),
        (("if next_time <= time:", "Trajectory memory limit reached"), "guards: time must advance; firing and memory limits"),
        (("if state[index] < 0:", "exceeds {MAX_COUNT}"), "count range checks"),
        (("# The NumPy views retain", "    return Trajectory("), "wrap the packed arrays without copying"),
    ]),
    "grid": ("stochsim/grid.py", "def make_grid(t_end, dt):", "    return counts[rows]", {
        "make": [("def make_grid(t_end, dt):", "return float(dt) * np.arange(points, dtype=np.float64)")],
        "sample": [("def sample_on_grid(times, counts, grid):", '"""Return the post-firing state')],
        "search": ['rows = np.searchsorted(times, grid, side="right") - 1'],
        "tie": [('# "right" goes past an event', 'rows = np.searchsorted(times, grid, side="right") - 1')],
        "read": ["return counts[rows]"],
    }, [
        (("times, counts, grid = np.asarray(times)", "Grid times must be finite"), "input checks"),
    ]),
    "ensemble": ("stochsim/ensemble.py", "    grid = make_grid(t_end, dt)", "    sd = np.sqrt(sum_squares / (n_runs - 1))", {
        "grid": ["grid = make_grid(t_end, dt)"],
        "runs": [("children = np.random.SeedSequence(seed).spawn(n_runs)", "sampled = sample_on_grid(path.times, path.counts, grid)")],
        "store": [("if samples is not None:", "samples[index] = sampled")],
        "welford": [("# Welford's update across runs.", "sum_squares += delta * (centered - mean_offset)")],
        "final": ["mean_offset += origin", "sd = np.sqrt(sum_squares / (n_runs - 1))"],
    }, [
        (("final_values = np.empty((n_runs, n_species)", 'storage_note = "All individual grid samples were retained."'), "result arrays and memory note"),
        (("if index < keep_runs:", "del path"), "keep a few runs for the overlay plot"),
        (("if progress is not None:", "progress(index + 1, n_runs)"), "progress callback"),
    ]),
    "v1": ("stochsim/validation.py", "def _v1(progress):", "        histograms.append((end, final, expected))", {
        "setup": ['model = _model("v1_birth_death")', "n, seed, dt = 1000, 437, 1.0", "for index, end in enumerate((100, 200)):"],
        "ensemble": [("ensemble = run_ensemble(compiled, end, dt, n, seed, keep_runs=0,", "progress=update if progress else None)")],
        "ratio": [("final = ensemble.final_values[:, 0]", "ratio = variance / mean")],
        "ci": [("# Large-N standard error", "lo, hi = ratio - half_width, ratio + half_width")],
        "lambda": [('ks, kd = model.rates["ks"], model.rates["kd"]', "expected = (ks / kd) * (1 - math.exp(-kd * end))")],
        "pass": ['"poisson_lambda": expected, "runtime_seconds": runtime, "passed": lo <= 1 <= hi,'],
    }, [
        (("def update(done, total):", "progress(index * total + done, 2 * total)"), "progress callback"),
    ]),
    "bootstrap": ("stochsim/validation.py", "def _bootstrap_curves(samples, rng, n_resamples", "    return means, sds", {
        "draw": [("# Draw run numbers once.", "paths = samples[indices]")],
        "stats": ["means[b] = paths.mean(axis=0)", "sds[b] = paths.std(axis=0, ddof=1)"],
        "loop": ["for b in range(n_resamples):"],
    }, [
        (("if progress is not None:", "progress(b + 1)"), "progress callback"),
    ]),
    "zscores": ("stochsim/validation.py", "    ref_mean, ref_sd = ref.mean(axis=0), ref.std(axis=0, ddof=1)", "    z_sd = _z_scores(platform.sd - ref_sd, sd_se)", {
        "zmean": [("ref_mean, ref_sd = ref.mean(axis=0)", "z_mean = _z_scores(platform.mean - ref_mean, mean_se)")],
        "boot": [("rng = np.random.Generator(np.random.PCG64(bootstrap_seed))", "(lambda b: progress(n + BOOTSTRAPS + b, total)) if progress else None)")],
        "zsd": ["sd_se = np.hypot(sds1.std(axis=0, ddof=1), sds2.std(axis=0, ddof=1))", "z_sd = _z_scores(platform.sd - ref_sd, sd_se)"],
    }, []),
    "permutation": ("stochsim/permutation.py", "def permutation_test(platform, reference", "        null_sd[start:end] = np.abs(z_sd).max(axis=1)", {
        "pool": [("pool = np.concatenate((platform[:, grid > 0], reference[:, grid > 0]))", "pool = pool.reshape(2 * n, -1).astype(np.float64)")],
        "sdse": [("centered = pool - pool.mean(axis=0)", "sd_se = pooled_sd * np.sqrt(")],
        "observed": [("moments = np.concatenate((pool, pool**2), axis=1)", "observed_mean, observed_sd, _ = _scores(")],
        "shuffle": [("rng = np.random.default_rng(seed)", "row[rng.choice(2 * n, size=n, replace=False)] = 1")],
        "null": [("z_mean, z_sd, mean_se = _scores(selected @ moments", "null_sd[start:end] = np.abs(z_sd).max(axis=1)")],
    }, [
        (('"""Compare gridded ensembles of equal size.', 'raise ValueError("Use at least one whole-run relabeling.")'), "docstring and input checks"),
        (("# An integer origin near the pooled mean", "pool -= np.rint(pool.mean(axis=0))"), "shift to an exact integer origin"),
    ]),
    "scores": ("stochsim/permutation.py", "def _scores(selected, totals, n, sd_se):", "    return z_mean, z_sd, mean_se", {
        "moments": [("sums_p, squares_p = np.split(selected, 2, axis=1)", "var_r = np.maximum(")],
        "zmean": [("mean_se = np.sqrt((var_p + var_r) / n)", "z_mean = np.where(difference == 0, 0, difference / mean_se)")],
        "zsd": [("sd_difference = np.sqrt(var_p) - np.sqrt(var_r)", "z_sd = np.divide(sd_difference, sd_se")],
    }, []),
    "peak": ("stochsim/permutation.py", "def _peak(scores, null, times, species):", "    }", {
        "observed": [("index = np.argmax(np.abs(scores))", "observed = float(abs(scores.flat[index]))")],
        "count": ["count = int(np.count_nonzero(null >= observed))"],
        "pvalue": ['"null_q95": float(q95), "exceedances": count, "p_value": (1 + count) / (1 + len(null)),'],
    }, [
        (("# Linear interpolation at the 95th percentile", "q95 = upper if lower == upper"), "95th percentile of the shuffles"),
    ]),
}


def find_line(lines, text, start=0, *, unique=True):
    hits = [i for i in range(start, len(lines)) if text in lines[i]]
    if not hits or (unique and len(hits) > 1):
        raise SystemExit(f"Anchor {text!r} matched {len(hits)} lines; update walkthrough/build.py.")
    return hits[0]


def resolve(lines, item, offset):
    if isinstance(item, str):
        index = find_line(lines, item)
        return [index + offset]
    first = find_line(lines, item[0])
    last = find_line(lines, item[1], first, unique=False)
    return list(range(first + offset, last + offset + 1))


def snippets():
    result = {}
    for name, (path, first_text, last_text, marks, folds) in SNIPPETS.items():
        source = (ROOT / path).read_text(encoding="utf-8").splitlines()
        first = find_line(source, first_text)
        last = find_line(source, last_text, first, unique=False)
        lines = source[first:last + 1]
        offset = first + 1  # Line numbers start at one.
        result[name] = {
            "file": path, "start": offset, "lines": lines,
            "marks": {mark: sorted({n for item in items for n in resolve(lines, item, offset)})
                      for mark, items in marks.items()},
            "folds": [[*(lambda r: (r[0], r[-1]))(resolve(lines, span, offset)), label] for span, label in folds],
        }
    return result


def section2():
    return parse_model((ROOT / "examples" / "section2_example.txt").read_text(encoding="utf-8"))


class RecordingGenerator:
    """Pass rng.random() through to PCG64 and keep each draw for display."""

    def __init__(self, seed):
        self._rng = np.random.Generator(np.random.PCG64(seed))
        self.draws = []

    def random(self):
        value = self._rng.random()
        self.draws.append(value)
        return value


def reaction_table(model, compiled):
    order = list(compiled.species) + [s.name for s in model.species if s.boundary]
    rows = []
    for reaction, (rate, first, second), updates in zip(model.reactions, compiled.channels, compiled.updates):
        def side(terms):
            return " + ".join(name if n == 1 else f"{n} {name}" for name, n in terms) or "∅"
        if first == -1:
            kind = "synthesis"
        elif second == -1:
            kind = "first"
        elif first == second:
            kind = "homo"
        else:
            kind = "hetero"
        rows.append({
            "name": reaction.name, "left": side(reaction.reactants), "right": side(reaction.products),
            "rate": reaction.rate, "k": rate, "slots": [first, second], "kind": kind,
            "updates": [[order[i], change] for i, change in updates],
        })
    return order, rows


def gillespie_data(model, seed=437, t_end=10):
    """Replay the run with recorded draws and check every row against simulate()."""
    compiled = compile_model(model)
    recorder = RecordingGenerator(seed)
    path = simulate(compiled, t_end, recorder)
    draws = iter(recorder.draws)
    state, time, firings = list(compiled.initial), 0.0, []
    while True:
        values = propensities(compiled, state)
        total = sum(values)
        if total == 0:
            break
        u1 = 1.0 - next(draws)
        while u1 == 1.0:
            u1 = 1.0 - next(draws)
        u2 = next(draws)
        tau = -math.log(u1) / total
        threshold = u2 * total
        cumulative, selected = 0.0, None
        for index, value in enumerate(values):
            if value > 0:
                selected = index
                cumulative += value
                if cumulative > threshold:
                    break
        step = {"t": time, "state": list(state), "a": values, "a0": total, "u1": u1, "u2": u2,
                "tau": tau, "next": time + tau, "q": threshold, "sel": selected}
        firings.append(step)
        if time + tau > t_end:
            step["sel"] = None
            break
        for index, change in compiled.updates[selected]:
            state[index] += change
        time = time + tau
        row = len(firings)
        if time != path.times[row] or state[:len(compiled.species)] != path.counts[row].tolist():
            raise SystemExit(f"The replay differs from simulate() at row {row}.")
    attempts = len(path.times) - (path.stop_reason == "no reaction possible")
    if len(firings) != attempts or next(draws, None) is not None:
        raise SystemExit("The replay used a different number of random draws.")
    return {"seed": seed, "T": t_end, "stop": path.stop_reason,
            "times": path.times.tolist(), "counts": path.counts.tolist(), "firings": firings}


def grid_data(trace):
    times, counts = np.array(trace["times"]), np.array(trace["counts"])
    result = {}
    for dt in (0.5, 1.0, 2.0):
        grid = make_grid(trace["T"], dt)
        rows = np.searchsorted(times, grid, side="right") - 1
        sampled = sample_on_grid(times, counts, grid)
        assert np.array_equal(sampled, counts[rows])
        result[f"{dt:g}"] = {"grid": grid.tolist(), "rows": rows.tolist(), "samples": sampled.tolist()}
    return result


def packed(array):
    array = np.asarray(array)
    if array.min() < 0 or array.max() > 255:
        raise SystemExit("Counts no longer fit in one byte; widen the packed format.")
    return {"shape": list(array.shape), "b64": base64.b64encode(array.astype(np.uint8).tobytes()).decode()}


def ensemble_data(model, seed=437, t_end=10, dt=1, n=200, keep=3):
    result = run_ensemble(compile_model(model), t_end, dt, n, seed, keep_runs=keep)
    samples = result.samples
    if not (np.allclose(result.mean, samples.mean(axis=0), rtol=0, atol=1e-9)
            and np.allclose(result.sd, samples.std(axis=0, ddof=1), rtol=0, atol=1e-9)):
        raise SystemExit("Welford statistics differ from the direct calculation.")
    return {"seed": seed, "T": t_end, "dt": dt, "N": n, "species": list(result.species),
            "grid": result.grid.tolist(), "mean": result.mean.tolist(), "sd": result.sd.tolist(),
            "samples": packed(samples),
            "kept": [{"times": p.times.tolist(), "counts": p.counts.tolist()} for p in result.kept_runs]}


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)


def comparison_data(summary, name, rates=None, official=None):
    """Recompute the platform runs used by V2/V2b and confirm the saved statistics."""
    filename, dt = COMPARISONS[name]
    seed, bootstrap_seed, permutation_seed = CONFIRMATORY[name]
    model = parse_model((ROOT / "examples" / f"{filename}.txt").read_text(encoding="utf-8"))
    _, ref = _read_reference(name, None, model, load_samples=True)
    if rates:
        model = replace(model, rates={**model.rates, **rates})
    platform = run_ensemble(compile_model(model), 100, dt, N_REFERENCE, seed, keep_runs=0)
    check = permutation_test(platform.samples, ref, platform.grid, platform.species,
                             permutation_seed, n_relabelings=1)
    for label in ("M", "S"):
        for key in ("observed", "time"):
            if not close(check[label][key], official[label][key]) or check[label]["species"] != official[label]["species"]:
                raise SystemExit(f"{name} {label} differs from the saved summary; rerun the validation first.")
    data = {"name": name, "seed": seed, "dt": dt, "n": N_REFERENCE, "species": list(platform.species),
            "grid": platform.grid.tolist(), "platform": packed(platform.samples), "official": official}
    if rates is None:
        data["reference"] = packed(ref)
        data["permutation_seed"] = permutation_seed
    if name == "v2" and rates is None:
        # The pointwise z curves exactly as _v2 computes them, from the same seeds.
        ref_mean, ref_sd = ref.mean(axis=0), ref.std(axis=0, ddof=1)
        mean_se = np.sqrt(platform.sd**2 / N_REFERENCE + ref_sd**2 / len(ref))
        z_mean = _z_scores(platform.mean - ref_mean, mean_se)
        rng = np.random.Generator(np.random.PCG64(bootstrap_seed))
        _, sds1 = _bootstrap_curves(platform.samples, rng, BOOTSTRAPS)
        _, sds2 = _bootstrap_curves(ref, rng, BOOTSTRAPS)
        se1, se2 = sds1.std(axis=0, ddof=1), sds2.std(axis=0, ddof=1)
        z_sd = _z_scores(platform.sd - ref_sd, np.hypot(se1, se2))
        saved = summary["checks"][name]["species"]
        for column, species in enumerate(platform.species):
            for metric, values in (("mean", z_mean), ("sd", z_sd)):
                if not close(float(np.max(np.abs(values[:, column]))), saved[species][metric]["max_abs_z"]):
                    raise SystemExit(f"{name} {species} {metric} z differs from the saved summary.")
        data.update({"bootstrap_seed": bootstrap_seed, "bootstraps": BOOTSTRAPS,
                     "z_mean": z_mean.tolist(), "z_sd": z_sd.tolist(),
                     "sd_se_platform": se1.tolist(), "sd_se_reference": se2.tolist()})
    return data


def figure(path):
    return "data:image/png;base64," + base64.b64encode((ROOT / path).read_bytes()).decode()


def inline(text):
    text = html.escape(text, quote=False)
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    return re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)


def notes(path):
    """Render the small Markdown subset used by notes_zh.md: ## module, ### card."""
    modules, module, card, block = {}, None, None, []

    def flush():
        if not block:
            return
        if block[0].startswith("|"):
            rows = [[c.strip() for c in line.strip("|").split("|")] for line in block
                    if not re.fullmatch(r"\|[\s:|-]+\|", line)]
            head = "".join(f"<th>{inline(c)}</th>" for c in rows[0])
            body = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in row) + "</tr>" for row in rows[1:])
            card["html"] += f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"
        elif re.match(r"(- |\d+\. )", block[0]):
            tag = "ul" if block[0].startswith("- ") else "ol"
            items = "".join("<li>" + inline(re.sub(r"^(- |\d+\. )", "", line)) + "</li>" for line in block)
            card["html"] += f"<{tag}>{items}</{tag}>"
        else:
            card["html"] += f"<p>{inline(' '.join(block))}</p>"
        block.clear()

    for raw in path.read_text(encoding="utf-8").splitlines() + [""]:
        line = raw.rstrip()
        if line.startswith("## "):
            flush()
            module = modules.setdefault(line[3:].strip(), [])
        elif line.startswith("### "):
            flush()
            card = {"title": inline(line[4:].strip()), "html": ""}
            module.append(card)
        elif not line:
            flush()
        elif card is not None:
            if block and (line.startswith("|") != block[0].startswith("|")
                          or bool(re.match(r"(- |\d+\. )", line)) != bool(re.match(r"(- |\d+\. )", block[0]))):
                flush()
            block.append(line)
    return modules


def build():
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    checks = summary["checks"]
    model = section2()
    order, reactions = reaction_table(model, compile_model(model))
    trace = gillespie_data(model)
    data = {
        "app_version": __version__,
        "validation_generated": summary["generated_utc"],
        "code": snippets(),
        "model": {
            "text": (ROOT / "examples" / "section2_example.txt").read_text(encoding="utf-8").splitlines(),
            "order": order, "fixed": [s.name for s in model.species if s.boundary],
            "initial": {s.name: s.initial for s in model.species}, "reactions": reactions,
        },
        "gillespie": trace,
        "grid": grid_data(trace),
        "ensemble": ensemble_data(model),
        "v1": {key: checks["v1"][key] for key in ("N", "seed", "dt", "cases", "ci_method", "passed")}
              | {"ks": 10.0, "kd": 0.1, "figure": figure("report/figures/v1.png")},
        "v2": comparison_data(summary, "v2", official=checks["v2"]["permutation"]),
        "v2b": comparison_data(summary, "v2b", official=checks["v2b"]["permutation"]),
        "v2b_k3": comparison_data(summary, "v2b", rates={"k3": 0.001},
                                  official=checks["negative_controls"]["cases"]["k3"]["permutation"]),
        "notes": notes(SRC / "notes_zh.md"),
    }
    v1_model = parse_model((ROOT / "examples" / "v1_birth_death.txt").read_text(encoding="utf-8"))
    assert (v1_model.rates["ks"], v1_model.rates["kd"]) == (data["v1"]["ks"], data["v1"]["kd"])
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    page = (SRC / "page.html").read_text(encoding="utf-8")
    script = "\n".join((SRC / name).read_text(encoding="utf-8") for name in SCRIPTS) + "\nWT.start();\n"
    for key, value in (("{{STYLE}}", (SRC / "style.css").read_text(encoding="utf-8")),
                       ("{{DATA}}", payload), ("{{SCRIPT}}", script)):
        page = page.replace(key, value)
    return page


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if index.html is out of date")
    args = parser.parse_args()
    page = build()
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_text(encoding="utf-8") != page:
            raise SystemExit("walkthrough/index.html is out of date. Run walkthrough/build.py.")
        print("walkthrough/index.html is up to date.")
        return
    OUTPUT.write_text(page, encoding="utf-8")
    print(f"Wrote {OUTPUT.relative_to(ROOT)} ({len(page.encode('utf-8')) / 1024:.0f} KiB).")


if __name__ == "__main__":
    main()
