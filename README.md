# Stochastic simulation platform for biologists

Watch molecule counts change one reaction at a time, then repeat the experiment to see how much independent runs differ. This BIOEN 437 platform runs on your computer and opens in your browser. You can start with the built-in examples, paste a reaction model or upload a plain-text file.

## Start in three steps

1. Install **Python 3.11** and save the complete project folder on your computer. On Windows, enable the Python launcher or add Python to PATH during installation.
2. Open the folder. On **macOS**, double-click `run_platform.command`. On **Windows**, double-click `run_platform.bat`. On **Linux**, open a terminal in the folder and run `./run_platform.sh`. The first launch needs an internet connection to install the app in the folder's own `.venv-app`. Keep the terminal window open while using the app.
3. When the browser opens, click **Check model** in the **Model** tab. The Section 2 example is already in the editor. If the browser stays closed, copy the local URL printed in the terminal into your browser. To finish, press Ctrl+C in the terminal.

The launchers look for Python 3.10 or newer and prefer 3.11. The tested environment is Python 3.11.4 on an Apple silicon Mac. The Windows launcher has not been tested on Windows.

## Try the Section 2 example

1. Check the model and inspect the species and reaction tables. A starts at 100 molecules. X is fixed at 10. The third reaction consumes two A molecules to make one D.
2. Open **Run**, choose **Single run**, use an end time of 10 and enter `437` as the random seed. Click **Run simulation**, then open **Results**. Select A and D to follow the reactant and product together.
3. Switch to **Ensemble** in Run. Try 200 runs, a grid spacing of 1 and 10 individual overlays. Run again and open Results to compare individual paths with their average.
4. Download a CSV for the numbers, a PNG for the current plot, the settings JSON to record the experiment, or Antimony for use in Tellurium. Editing the model clears its results. Download anything you want to keep before changing the text or closing the session.

## Read the results

| View | What a value means |
|---|---|
| Single trajectory | Each step starts at a reaction firing and holds until the next firing. The last step extends to the requested end for display. The CSV contains time zero and one row per actual firing. |
| Ensemble | At every grid time, the line is the mean across independent runs. Shading extends one **sample standard deviation** above and below that mean. It describes variation between runs. The thin steps are individual trajectories. |
| Grid | A run contributes its count after the last firing at or before each grid time. For an end time of 5 and spacing of 2, the CSV contains times 0, 2 and 4. All paths still run through time 5. |
| Seed | A blank seed chooses a new one and Results shows the number used. Reuse the seed with the same model, mode, settings and app version to reproduce the data. An ensemble's master seed gives each run its own random stream. |

Time is in the units of your model's rate constants. Fixed species can affect how fast a reaction occurs and keep their initial count throughout. The CSV includes every changing species, regardless of the current plot selection. An absorbing state means that no further reaction is possible. Its counts hold through the end time.

## Model-language cheat sheet

Use one statement per line. Paste this short model into the editor to try synthesis, pairing and a fixed species together.

```text
# A fixed supply of X produces A. Two A molecules can form D.
supply: $X -> A; ks
pair: 2 A -> D; kp
X = 10
A = 0
D = 0
ks = 0.2
kp = 0.001
```

| To describe | Write |
|---|---|
| Make A at a constant rate | `-> A; ks` |
| Remove one A | `A -> ; kd` |
| Bind two distinct molecules | `A + B -> C; kb` |
| Bind two copies of A | `2 A -> D; kp` or `A + A -> D; kp` |
| Give a reaction a name | `bind: A + B -> C; kb` |
| Set a count or rate | `A = 100` or `kb = 1e-3` on its own line. End the line after the number. |

- Write a **rate name** after each reaction's semicolon. The app multiplies that constant by the number of possible reactant combinations. Pairing identical molecules uses `kp*A*(A-1)/2`.
- Assign every species and rate name once, in any order. Species counts must be whole numbers. Rates and counts must be nonnegative. Names are case-sensitive, start with a letter or underscore and may contain digits. Give reactions, species and rates distinct names. Antimony reserves names such as `time`.
- Each reaction can consume up to two molecules, including fixed reactants. A `$` prefix anywhere fixes that species across the model. Use its bare name in assignments. Blank lines and text following `#` are ignored.
- Upload UTF-8 model text with a `.txt`, `.ant` or `.antimony` extension. Input follows the course grammar above. The **Antimony download** expands it into a complete Tellurium model with a unit-volume compartment and explicit rate laws.

For a large ensemble, watch the completed-run counter. While it is running, use **Stop** at the top right to cancel. Only completed ensembles provide results and downloads. The app can stream means and standard deviations when the full array of grid samples would exceed the memory budget. A limit on event history or overlay storage stops the run with an explanation. Reducing the end time or number of overlays can help.

## For graders and developers

### Code and evidence

| Path | Role |
|---|---|
| `app.py`, `.streamlit/config.toml` | Model, Run, Results, Validation and Help in the browser |
| `stochsim/model.py`, `parser.py` | Named species and reactions, line diagnostics and compiled reaction tables |
| `stochsim/ssa.py` | Gillespie direct method and firing limits |
| `stochsim/grid.py`, `ensemble.py` | Last-event sampling, independent PCG64 streams, means and sample SDs |
| `stochsim/export.py`, `plotting.py` | CSV, settings, explicit Antimony and Matplotlib figures |
| `examples/`, `tests/` | Valid and broken models, engine and browser-interface tests |
| `stochsim/validation.py`, `stochsim/permutation.py`, `scripts/run_validation.py` | Shared experiments, whole-run relabeling test and evidence generator |
| `validation/tellurium_reference.py`, `validation/reference/` | Independent Tellurium generator, exported models, individual gridded runs, summary CSVs and provenance |
| `report/figures/`, `report/validation_summary.json` | Generated validation figures, statistics, decisions and timings |
| `report/report.md`, `docs/讲解_zh.md` | Final report, Chinese code walkthrough and demo script |
| `walkthrough/build.py`, `walkthrough/src/`, `walkthrough/index.html` | Offline interactive walkthrough of the code and validation statistics for the demo |
| `docs/DECISIONS.md` | Implementation choices, resource limits and pre-registered validation settings |

### Run the tests and validation

From the project folder, use the developer environment for all checks, including the optional Tellurium round-trip. These examples use a macOS or Linux shell. In Windows PowerShell use `py -3.11` to create the environment and `.\.venv\Scripts\python.exe` for subsequent Python commands.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt -r requirements-dev.txt -r requirements-validation.txt
.venv/bin/python -m pytest
.venv/bin/python scripts/run_validation.py
```

The launcher maintains **`.venv-app`** for exploring models, downloading results and running the live checks against the included data. **`.venv`** is the developer environment. It adds pytest, Tellurium and RoadRunner for testing and generating independent references. On the course Mac you can use either existing environment directly. The pytest command above includes slow tests. Use `-m 'not slow'` for the fast suite.

### Read the validation results

- **V1** asks whether the final birth–death counts have the spread predicted by a Poisson distribution. It reports the variance/mean ratio and its confidence interval at two end times.
- **V2 and V2b** compare the synthesis chain and the six-reaction example against Tellurium. Each side contributes 500 complete runs. We shuffle the simulator labels 9,999 times, keeping all times and species from a run together. The decision uses the largest standardized mean and SD differences. Each model passes if both permutation p-values are at least 0.01.
- **The V2 plots** show where the means and spreads differ. Mean differences use the two-sample standard error. SD differences use uncertainty estimated by bootstrapping whole paths. Around 5% of pointwise scores can fall outside ±2 and nearby times tend to move together. The two p-values decide the comparison.
- **V3** replays seeds and compares event times, counts, CSV hashes and ensemble statistics. **Parser checks** show whether three broken examples identify the expected lines.

The Stage 2 rule rejected both exploratory comparisons. Its mean criterion alone often rejected randomly shuffled labels. The new rule and seeds were fixed before generating fresh confirmatory ensembles. The command-line runner records the exploratory replay, both confirmatory decisions, the response to two deliberate rate errors and the exported reaction-rate cross-check. It saves five figures and exits successfully only when the required checks pass. The app's **Validation** tab runs each main experiment live. V1–V3 are listed first, and V2b and the parser checks are under **Additional checks**. [Numerical results](report/validation_summary.json) · [Protocol and decisions](docs/DECISIONS.md)

### Regenerate the references and export check

The published confirmatory bundles are `validation/reference/v2.*` and `v2b.*`. The original Stage 2 bundles are in the adjacent `exploratory/` directory. To reproduce either seed set in a separate directory, run from the project root:

```sh
.venv/bin/python validation/tellurium_reference.py --set confirmatory --output-dir .cache/reference-confirmatory
.venv/bin/python validation/tellurium_reference.py --set exploratory --output-dir .cache/reference-exploratory
.venv/bin/python validation/propensity_check.py
```

Upload the matching `.npz` in **Validation** to use a replay. With no output directory, the confirmatory generator writes to the published paths, and exploratory replays go to `.cache/reference-exploratory`. Each bundle contains the gridded trajectories, species order, grid and metadata. The CSV supplies means and sample SDs and the JSON records versions, date, seeds, model hash and the native-grid probe. The generator loads the exported Antimony, assigns a separate Tellurium seed per run and samples the last firing at or before each grid time.

The propensity check evaluates both implementations at identical randomly chosen molecule counts, including fixed species. It writes `validation/reference/propensity_check.json`. The validation runner includes this file in its summary so the app environment can reproduce the comparisons using NumPy alone for the statistics.

### Check or rebuild the course report

The [PDF report](report/report.pdf) includes the validation figures and a screenshot of the running app. To verify the Markdown and print-ready HTML against the saved numbers, run `.venv/bin/python scripts/build_report.py --check`. After a new validation run, omit `--check` to rebuild both files. To update the PDF, open `report/report.html` and print to PDF on US Letter with browser headers and footers off. [Chinese walkthrough and five-minute demo](docs/讲解_zh.md)

### Open or rebuild the interactive walkthrough

`walkthrough/index.html` is a single self-contained page that opens offline in any browser. Six views step through propensities, the Gillespie loop, grid sampling and ensemble statistics, and the statistics behind V1 and V2. Each code panel is cut from the current source and keeps its real line numbers. Numbers labeled as platform data are recomputed with the platform's own functions when the page is built and checked against `report/validation_summary.json`. Teaching examples are labeled as such and run in the browser. Use → and ← to step, 1–6 to open a view, H for the overview and F for full screen. After changing `stochsim/` or rerunning the validation, rebuild the page with `.venv/bin/python walkthrough/build.py`. Add `--check` to confirm that the page is up to date; `tests/test_walkthrough.py` checks the code panels against the source.

### Tested versions

Platform 1.0.0, CPython 3.11.4, NumPy 2.2.6, Matplotlib 3.10.8, Streamlit 1.50.0 and pytest 9.0.2. The independent generator used Tellurium 2.2.11.2, libroadrunner 2.10.0 and Antimony 3.3.0. Exact package pins are split between `requirements.txt` (app), `requirements-dev.txt` (tests) and `requirements-validation.txt` (reference generator).
