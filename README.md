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

For a large ensemble, watch the completed-run counter. The app can stream means and standard deviations when the full array of grid samples would exceed the memory budget. A limit on event history or overlay storage stops the run with an explanation. Reducing the end time or number of overlays can help.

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
| `stochsim/validation.py`, `scripts/run_validation.py` | Experiments shared by the app and the command-line validation runner |
| `validation/tellurium_reference.py`, `validation/reference/` | Independent Tellurium generator, exported models, individual gridded runs, summary CSVs and provenance |
| `report/figures/`, `report/validation_summary.json` | Generated validation figures, statistics, decisions and timings |
| `docs/DECISIONS.md` | Implementation choices, resource limits and validation criteria |

### Run the tests and validation

From the project folder, use the developer environment for all checks, including the optional Tellurium round-trip. These examples use a macOS or Linux shell. In Windows PowerShell use `py -3.11` to create the environment and `.\.venv\Scripts\python.exe` for subsequent Python commands.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt -r requirements-dev.txt -r requirements-validation.txt
.venv/bin/python -m pytest
.venv/bin/python scripts/run_validation.py
```

The existing developer environment on the course Mac was installed with uv. There you can invoke `.venv/bin/python` directly. Pytest includes the slow analytical tests. Use `-m 'not slow'` for the fast suite. The optional export tests skip when Tellurium is absent. The app and the validation comparisons can run from `.venv-app` using the bundled reference data.

The validation runner writes one PNG per check and the numerical results to `report/validation_summary.json`. In the app, open **Validation** to run an individual check live. V1 compares the birth–death distribution with its Poisson prediction at two end times. V2 and V2b compare 500 platform trajectories with 500 independent Tellurium trajectories. A species passes when both its mean and SD have at least 90% of positive grid times within two standard errors and an absolute mean z-score below 0.5. V3 replays a saved seed and compares complete trajectories, CSV hashes and ensemble statistics. The parser check verifies the lines reported for three broken models.

**Stage 2 results.** V1, V3 and the parser checks pass. The fixed-seed V2 and V2b comparisons each miss at least one required threshold. The runner therefore exits with status 1 after saving all five figures and the summary. Consecutive grid points share trajectories, so a single fluctuation can affect several times. The summary includes the observed fractions and z-scores alongside a whole-run bootstrap estimate of their sampling ranges. [Validation results](report/validation_summary.json)

### Regenerate the Tellurium reference

```sh
.venv/bin/python validation/tellurium_reference.py
.venv/bin/python scripts/run_validation.py
```

The generator loads `validation/reference/v2.ant` and `v2b.ant`, the platform exports of `examples/v2_chain.txt` and `section2_example.txt`. To refresh an exported input, check its example in Model, download Antimony and save it under the corresponding reference filename. The generator records one seed per run, checks the fixed-grid output against the variable-step history and uses last-event sampling when those disagree. Each NPZ includes the full trajectories on the grid, species order and metadata. Each JSON records the generation date, versions, seeds, model hash and grid check. The CSV contains the reference means and sample SDs.

For a side-by-side rerun, pass `--output-dir .cache/reference-replay` to the reference generator, then upload its `v2.npz` or `v2b.npz` in the corresponding Validation section. The generated file can be used from another machine with the same platform model.

### Tested versions

Platform 1.0.0, CPython 3.11.4, NumPy 2.2.6, Matplotlib 3.10.8, Streamlit 1.50.0 and pytest 9.0.2. The independent generator used Tellurium 2.2.11.2, libroadrunner 2.10.0 and Antimony 3.3.0. Exact package pins are split between `requirements.txt` (app), `requirements-dev.txt` (tests) and `requirements-validation.txt` (reference generator).
