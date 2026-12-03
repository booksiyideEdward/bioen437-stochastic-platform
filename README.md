# Stochastic simulation platform for biologists

This BIOEN 437 project follows individual reaction firings and measures how molecule counts vary across independent runs of the same model. Stage 1 provides the Python engine and text exports.

## Try the Section 2 model

The example in `examples/section2_example.txt` includes synthesis, degradation, binding and a fixed species. Its single-run CSV records the initial counts and the counts after every firing.

From the project directory, use Python 3.11 to set up the environment. If the developer environment is already installed, start with the example below.

```sh
export UV_CACHE_DIR="$PWD/.cache/uv" MPLCONFIGDIR="$PWD/.cache/mpl" XDG_CACHE_HOME="$PWD/.cache"
uv venv --python python3.11 .venv
uv pip install --python .venv/bin/python -r requirements.txt -r requirements-dev.txt -r requirements-validation.txt
```

Run this short example in a terminal to print a single trajectory and the average and sample standard deviation from 20 runs.

```sh
.venv/bin/python - <<'PY'
from pathlib import Path
import numpy as np
from stochsim import compile_model, ensemble_csv, parse_model, run_ensemble, simulate, trajectory_csv

model = parse_model(Path("examples/section2_example.txt").read_text())
compiled = compile_model(model)
rng = np.random.Generator(np.random.PCG64(437))
print(trajectory_csv(simulate(compiled, t_end=1, rng=rng)))
ensemble = run_ensemble(compiled, t_end=2, dt=0.5, n_runs=20, seed=437)
print(ensemble_csv(ensemble))
PY
```

Each single-run count holds until the next firing. In the ensemble CSV, `A_mean` and `A_sd` describe the spread of A across independent runs at the indicated time. A fixed species such as `$X` contributes to reaction rates and keeps its starting count.

## Developer tests

```sh
.venv/bin/python -m pytest
```

This includes the slow analytical checks. Use `-m "not slow"` for the fast tests or `-m slow` for the statistical and memory checks. The export test uses Tellurium when installed. The simulation engine itself depends on NumPy.

The `stochsim/` modules cover parsing, model compilation, single trajectories, regular grids, ensembles, CSV, settings JSON and Antimony export. The example models live in `examples/` and implementation choices in `docs/DECISIONS.md`. The browser interface and formal validation suite are scheduled for Stage 2.
