"""Browser interface for editing models, running simulations and checking their output."""

from datetime import datetime, timezone
import json
from pathlib import Path
from time import monotonic

import numpy as np
import streamlit as st

from stochsim import (
    ModelError, __version__, compile_model, ensemble_csv, parse_model, run_ensemble,
    run_settings, simulate, to_antimony, trajectory_csv,
)
from stochsim.ensemble import resolve_seed
from stochsim.export import propensity_formula
from stochsim.grid import grid_size
from stochsim.model import checked_time
from stochsim.plotting import ensemble_figure, figure_png, single_figure
from stochsim.validation import reference_info, run_check


EXAMPLES = Path(__file__).resolve().parent / "examples"
DEFAULT = EXAMPLES / "section2_example.txt"
EXAMPLE_FILES = {
    "Section 2 · Six reactions": DEFAULT,
    "V1 · Birth and death": EXAMPLES / "v1_birth_death.txt",
    "V2 · Synthesis and conversion": EXAMPLES / "v2_chain.txt",
}
for path in sorted(EXAMPLES.glob("broken_*.txt")):
    label = path.stem.removeprefix("broken_").replace("_", " ")
    EXAMPLE_FILES[f"Broken example · {label}"] = path

WHOLE_RUN_CHECK = (
    "We compare 500 runs from each simulator. We shuffle which simulator each whole run "
    "came from 9,999 times, keeping its species and time points together. In each shuffle we "
    "find the largest differences in average count and in spread across all species and times "
    "after zero, measured in standard errors. A small p-value means that shuffles rarely "
    "produce a difference this large. Both p-values must be at least 0.01 to pass."
)
CHECKS = {
    "v1": ("V1 · Steady-state spread",
           "When molecules are made at a constant rate and decay independently, the final "
           "count follows a Poisson distribution. Its variance equals its mean. We test "
           "this ratio across 1,000 runs at each of two end times. Each 95% interval uses "
           "the ratio plus or minus 1.96 times the approximate standard error √(2/(N−1)). "
           "Both intervals must include 1 to pass."),
    "v2": ("V2 · Agreement with Tellurium",
           "Both simulators follow the same synthesis and conversion chain. " + WHOLE_RUN_CHECK),
    "v2b": ("V2b · Section 2 agreement",
            "The six-reaction example includes binding between two copies of A and synthesis "
            "driven by fixed X. " + WHOLE_RUN_CHECK),
    "v3": ("V3 · Seed reproducibility",
           "Repeating a seed should reproduce every firing time, count and CSV byte. A new "
           "seed should change the path. Repeating the master seed for an ensemble should "
           "also reproduce its means and standard deviations."),
    "parser": ("Parser checks",
               "Check that the Section 2 example loads and that three broken models point "
               "to the expected line for a missing rate, a negative count and a reaction "
               "with too many reactants."),
}
CORE_CHECKS = ("v1", "v2", "v3")    # Required by the course
EXTRA_CHECKS = ("v2b", "parser")    # Additional evidence, folded away by default


def load_example():
    name = st.session_state.example
    if name:
        st.session_state.editor = EXAMPLE_FILES[name].read_text(encoding="utf-8")
        st.session_state.example = None  # The same example can be selected again after edits.
        st.session_state.pop("upload_error", None)


def load_upload():
    upload = st.session_state.model_file
    st.session_state.pop("upload_error", None)
    if upload:
        try:
            st.session_state.editor = upload.getvalue().decode("utf-8-sig")
        except UnicodeDecodeError:
            st.session_state.upload_error = "Save the model as UTF-8 plain text and upload it again."


def show_issue(issue, *, warning=False):
    display = st.warning if warning else st.error
    display(f"Line {issue.line} · {issue.message}")
    st.code(issue.text, language=None)
    st.caption(issue.hint)


def equation(reaction, fixed):
    def side(terms):
        return " + ".join(
            (f"{n} " if n != 1 else "") + ("$" if name in fixed else "") + name
            for name, n in terms
        )
    return f"{side(reaction.reactants)} → {side(reaction.products)}".strip()


def model_tab():
    state = st.session_state
    st.subheader("Check a reaction model")
    st.write("Start with the example below. Click **Check model**, then open the **Run** tab.")
    source, file = st.columns(2)
    source.selectbox("Load an example", EXAMPLE_FILES.keys(), index=None, key="example",
                     placeholder="Choose a model…", on_change=load_example,
                     help="Choosing an example replaces the editor text. Broken examples demonstrate error messages.")
    file.file_uploader("Upload a model", type=["txt", "ant", "antimony"], key="model_file",
                       on_change=load_upload, help="Choose UTF-8 plain text in the model language shown in Help.")
    if "upload_error" in state:
        st.error(state.upload_error)
    if "editor" not in state:
        state.editor = DEFAULT.read_text(encoding="utf-8")
    text = st.text_area("Model text", key="editor", height=245,
                        help="Write one reaction or assignment per line. A # begins a comment.")
    if text != state.get("checked_text"):
        if state.pop("result", None) is not None:
            state.cleared_result = True
        state.pop("model", None)
        state.pop("issues", None)
    if state.get("cleared_result"):
        st.info("The model changed. Its previous results were cleared. Check this model and run it again.")
    if st.button("Check model", key="check", type="primary", help="Check each reaction and assigned value."):
        state.checked_text = text
        try:
            state.model = parse_model(text)
            state.pop("issues", None)
        except ModelError as exc:
            state.issues = exc.issues
            state.pop("model", None)
    for issue in state.get("issues", []):
        show_issue(issue)
    model = state.get("model")
    if model is None:
        return
    st.success(f"Model ready · {len(model.species)} species and {len(model.reactions)} reactions. Open Run to continue.")
    for issue in model.warnings:
        show_issue(issue, warning=True)
    species_panel, reactions_panel = st.columns([1, 2])
    species_panel.markdown("**Species**")
    if model.species:
        species_panel.dataframe([{"Species": s.name, "Initial count": s.initial, "Fixed": s.boundary}
                                 for s in model.species], hide_index=True)
    else:
        species_panel.caption("This model has no species.")
    fixed = {s.name for s in model.species if s.boundary}
    reactions_panel.markdown("**Reactions**")
    reactions_panel.dataframe([
        {"Name": r.name, "Equation": equation(r, fixed), "Rate constant": r.rate,
         "Value": model.rates[r.rate], "Propensity": propensity_formula(r)} for r in model.reactions
    ], hide_index=True)
    st.download_button("Download Antimony", to_antimony(model), "model.ant", "text/plain",
                       key="model_ant", on_click="ignore", help="Includes explicit rate laws for Tellurium.")


def new_seed():
    st.session_state.seed = str(resolve_seed())


def limit_overlays():
    state = st.session_state
    if state.get("keep", 0) > state.n:
        state.keep = state.n


def progress_display(label, unit):
    """Frequent UI updates let Streamlit process a Stop request between paths."""
    bar = st.progress(0, text=label)
    last_update = 0.0

    def update(done, total):
        nonlocal last_update
        now = monotonic()
        if done == total or now - last_update >= 0.15:
            bar.progress(done / total, text=f"{label} · {done:,} of {total:,} {unit}")
            last_update = now
    return bar, update


def run_tab():
    state = st.session_state
    st.subheader("Run the model")
    mode = st.radio("Simulation mode", ["Single run", "Ensemble"], horizontal=True, key="mode",
                    help="A single run follows one trajectory. An ensemble measures variation across repeated runs.")
    time_col, seed_col = st.columns(2)
    end = time_col.number_input("End time (T)", min_value=0.0, value=100.0, key="end",
                                help="Use the same time unit as your rate constants.")
    seed_text = seed_col.text_input("Random seed", key="seed", placeholder="Choose automatically",
                                    help="Use a nonnegative whole number to repeat a run. Blank chooses a fresh seed.")
    seed_col.button("New random seed", on_click=new_seed, help="Put a new reusable seed in the field above.")
    n, dt, keep = 1, None, 0
    if mode == "Ensemble":
        run_col, grid_col, overlay_col = st.columns(3)
        n = run_col.number_input("Number of runs (N)", min_value=2, value=200, step=1,
                                 key="n", on_change=limit_overlays,
                                 help="Run at least two trajectories to estimate variation.")
        dt = grid_col.number_input("Grid spacing (dt)", min_value=0.0, value=1.0, step=0.1,
                                   key="dt", help="Time between measurements. Choose a positive spacing at most T.")
        keep = overlay_col.number_input("Individual runs to overlay", min_value=0, value=10,
                                        step=1, key="keep", help="Draw up to N trajectories behind "
                                        "the mean. Choose 0 for just the band.")
    ready = True
    try:
        checked_time(end, allow_zero=mode == "Single run")
        if seed_text.strip():
            resolve_seed(seed_text)
        if dt is not None:
            points = grid_size(end, dt)
            st.caption(f"{points:,} grid points · last grid time = {(points - 1) * dt:g}")
            if keep > n:
                raise ValueError(f"Choose at most {n} overlays for an ensemble of {n} runs.")
            if n >= 1_000 or n * points >= 1_000_000:
                st.warning("This large ensemble may take minutes. Follow completed runs below. "
                           "Use Stop in the top-right toolbar to cancel. After stopping, "
                           "change any setting to refresh the page.")
    except ValueError as exc:
        ready = False
        st.error(str(exc))
    if "model" not in state:
        ready = False
        st.info("Open Model and click Check model before running.")
    if not st.button("Run simulation", key="simulate", disabled=not ready, type="primary",
                     help="Start a new simulation with the checked model and these settings."):
        return
    state.pop("result", None)
    bar, update = progress_display("Simulating", "runs")
    try:
        seed = resolve_seed(seed_text)
        compiled = compile_model(state.model)
        if dt is None:
            path = simulate(compiled, end, np.random.Generator(np.random.PCG64(seed)))
            update(1, 1)
        else:
            path = run_ensemble(compiled, end, dt, n, seed, keep_runs=keep, progress=update)
        settings = run_settings(state.editor, seed=seed, n_runs=n, dt=dt, t_end=end)
        state.result = (path, settings)
        state.plotted_species = list(path.species)
        state.cleared_result = False
        st.success(f"Completed with seed {seed}. Open Results to see the plot and downloads.")
    except (ValueError, OverflowError) as exc:
        st.error(f"Simulation stopped. {exc}")
    finally:
        bar.empty()


def results_tab():
    state = st.session_state
    st.subheader("Simulation results")
    if "result" not in state:
        st.info("The model changed. Run it again for new results." if state.get("cleared_result")
                else "Complete a simulation in Run to see its trajectory or ensemble.")
        return
    result, settings_json = state.result
    settings = json.loads(settings_json)
    end = settings["T"]
    single = settings["mode"] == "single"
    if single:
        st.write(f"**Single run** · T = {end:g} · {len(result.times) - 1:,} firings · {result.stop_reason}")
    else:
        st.write(f"**Ensemble** · {result.n_runs:,} runs · T = {end:g} · "
                 f"{len(result.grid):,} grid points · last grid time = {result.grid[-1]:g}")
        st.caption(result.storage_note)
    st.write(f"Seed used · **{settings['seed']}**")
    selected = st.multiselect("Species to plot", result.species, key="plotted_species",
                              help="Choose the changing species to show. The CSV includes every changing species.")
    png = None
    if selected:
        make_figure = single_figure if single else ensemble_figure
        png = figure_png(make_figure(result, end, selected))
        st.image(png, width="stretch")
    else:
        st.info("Choose a species above to draw the plot." if result.species else
                "This model has no changing species. The CSV records the time values.")
    if result.species:
        if single:
            st.markdown(f"**Molecule counts at T = {end:g}**")
            st.dataframe([{"Species": name, "Final count": int(result.counts[-1, i])}
                          for i, name in enumerate(result.species)], hide_index=True)
        else:
            st.markdown(f"**Across runs at the last grid time ({result.grid[-1]:g})**")
            st.dataframe([{"Species": name, "Mean": result.mean[-1, i], "Sample SD": result.sd[-1, i]}
                          for i, name in enumerate(result.species)], hide_index=True)
    csv_col, png_col, settings_col, ant_col = st.columns(4)
    csv_data = trajectory_csv(result) if single else ensemble_csv(result)
    csv_name = "trajectory.csv" if single else "ensemble.csv"
    csv_col.download_button("Download CSV", csv_data, csv_name, "text/csv", on_click="ignore")
    if png is not None:
        png_col.download_button("Download PNG", png, "simulation.png", "image/png", on_click="ignore")
    settings_col.download_button("Download settings", settings_json, "run_settings.json",
                                 "application/json", on_click="ignore")
    ant_col.download_button("Download Antimony", to_antimony(state.model), "model.ant",
                            "text/plain", key="results_ant", on_click="ignore")


def comparison_tables(summary):
    rows = []
    for key, label in (("M", "Mean count (M)"), ("S", "Sample SD (S)")):
        stat = summary["permutation"][key]
        rows.append({"Measure": label, "Largest difference (SE)": f"{stat['observed']:.3f}",
                     "Species": stat["species"], "Time": f"{stat['time']:g}",
                     "95th percentile after shuffling": f"{stat['null_q95']:.3f}",
                     "p-value": f"{stat['p_value']:.4f}"})
    st.dataframe(rows, hide_index=True)
    st.markdown("**Pointwise diagnostic**")
    st.write("The z curves show the difference at each time in units of Monte Carlo standard error. "
             "About 5% of points are expected outside ±2, often in clusters because nearby times "
             "share the same runs. For the SD curve, we resample whole runs to estimate uncertainty. "
             "The permutation test estimates SD uncertainty from the pooled runs.")
    st.caption("Persistent systematic disagreement will trigger debugging; isolated deviations "
               "are expected across many correlated grid points.")
    rows = []
    for species, measures in summary["species"].items():
        for measure, stats in measures.items():
            rows.append({"Species": species, "Measure": "Mean" if measure == "mean" else "SD",
                         "Grid points within ±2": f"{stats['within_two']}/{stats['points']} "
                                                  f"({stats['fraction_within_two']:.1%})",
                         "Maximum |z|": stats["max_abs_z"], "Average z": stats["mean_z"]})
    st.dataframe(rows, hide_index=True)


def reference_date(timestamp):
    """Show generated ISO timestamps in UTC; preserve older provenance text."""
    try:
        date = datetime.fromisoformat(timestamp.replace("Z", "+00:00"))
        if date.tzinfo is not None:
            return date.astimezone(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    except (ValueError, OverflowError):
        pass
    return timestamp


def validation_tab():
    st.subheader("Validation checks")
    st.write("Run a check to see its measurements and download its figure. These checks use their own fixed models and seeds.")
    for name in CORE_CHECKS:
        with st.expander(CHECKS[name][0]):
            validation_check(name)
    # Streamlit cannot nest expanders, so each extra check sits in a bordered box.
    with st.expander("Additional checks · V2b and parser"):
        st.caption("Extra evidence beyond V1–V3: the six-reaction Section 2 model against Tellurium, "
                   "and line-numbered errors for broken models.")
        for name in EXTRA_CHECKS:
            with st.container(border=True):
                st.markdown(f"**{CHECKS[name][0]}**")
                validation_check(name)


def validation_check(name):
    state = st.session_state
    title, explanation = CHECKS[name]
    st.write(explanation)
    reference = None
    ready = True
    result_key = f"validation_{name}"
    if name in ("v2", "v2b"):
        reference = st.file_uploader(
            "Use a newer Tellurium reference", type=["npz"], key=f"reference_{name}",
            help="Upload the matching .npz bundle written by validation/tellurium_reference.py. "
                 "Leave empty to use the reference included with the platform.")
        # Check each upload once. Replacing it invalidates the previous comparison.
        file_id = reference.file_id if reference is not None else "included"
        info_key = f"reference_info_{name}"
        if state.get(info_key, (None,))[0] != file_id:
            state.pop(result_key, None)
            try:
                info = reference_info(name, reference)
                state[info_key] = (file_id, info, None)
            except (ValueError, OSError) as exc:
                state[info_key] = (file_id, None, str(exc))
        _, info, error = state[info_key]
        if error:
            ready = False
            st.error(f"Reference could not be used. {error}")
        else:
            source = "Uploaded" if reference is not None else "Included"
            st.caption(f"{source} reference generated {reference_date(info['date'])} · Tellurium "
                       f"{info['tellurium_version']} · RoadRunner {info['roadrunner_version']}")
    if st.button("Run", key=f"check_{name}", disabled=not ready,
                 help=f"Run {title} with its specified settings."):
        state.pop(result_key, None)
        bar, update = progress_display("Checking", "steps")
        try:
            outcome = run_check(name, reference=reference, progress=update)
            state[result_key] = (outcome.summary, outcome.lines, figure_png(outcome.figure))
        except (ValueError, OSError, OverflowError) as exc:
            st.error(f"Check could not finish. {exc}")
        finally:
            bar.empty()
    if result_key in state:
        summary, lines, png = state[result_key]
        passed = summary["passed"]
        (st.success if passed else st.error)("PASS" if passed else "FAIL")
        if name in ("v2", "v2b"):
            comparison_tables(summary)
        else:
            for line in lines:
                st.text(line)
        st.image(png, width="stretch")
        st.download_button("Download check figure", png, f"{name}.png", "image/png",
                           on_click="ignore", key=f"png_{name}")


def help_tab():
    st.subheader("Model language")
    st.markdown("""
- Write one reaction or assignment per line. Text after `#` is a comment.
- Write a reaction as `A + B -> C; k1`. Give it a name with `J1:` if desired.
- Write each initial count and each rate constant on its own line, such as `A = 12` or `k1 = 0.1`. Leave off the closing semicolon.
- Names are case-sensitive. Use letters, numbers and underscores, beginning with a letter or underscore. Give each name one role.
- Counts are whole numbers of molecules. Counts and rates can be zero or positive.
- Leave the left side empty for synthesis (`-> A; ks`) or the right side empty for degradation (`A -> ; kd`).
- Use at most two reactant molecules per reaction. Both `2 A` and `A + A` consume two copies of A.
- A dollar sign fixes a species throughout the model. For `$X -> A; k6`, X keeps its starting count and the firing rate is k6 times X.
""")
    with st.expander("Section 2 example"):
        st.code(DEFAULT.read_text(encoding="utf-8"), language=None)
    st.subheader("Read the plots")
    st.write("A step is a change in molecule count at a firing. The horizontal segment holds "
             "that count until the next change or the end time. The single-run CSV has an initial "
             "row and one row per firing.")
    st.write("In an ensemble, the line shows the mean across runs. The band extends one sample "
             "standard deviation on either side and describes the spread among trajectories. "
             "At each grid time, a run contributes the count after its most recent firing at or "
             "before that time. The last grid time can fall before the end of the simulation.")
    st.subheader("Repeat a simulation")
    st.write("A seed sets the random number sequence. Keep the model text, run settings, seed and "
             "app version to repeat a simulation exactly. Each ensemble run gets its own sequence "
             "from the master seed. With a blank seed, Results shows the value chosen for you. "
             "Download the settings JSON to keep it with your data.")


def main():
    st.set_page_config(page_title="Stochastic simulation platform", layout="wide")
    st.title("Stochastic simulation platform")
    model, run, results, validation, help_panel = st.tabs(["Model", "Run", "Results", "Validation", "Help"])
    with model:
        model_tab()
    with run:
        run_tab()
    with results:
        results_tab()
    with validation:
        validation_tab()
    with help_panel:
        help_tab()
    st.divider()
    st.caption(f"BIOEN 437 · Stochastic simulation platform · Version {__version__}")


if __name__ == "__main__":
    main()
