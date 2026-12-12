# Stochastic simulation of biochemical reaction networks

Zhongwei Huang, BIOEN 437

Code: <https://github.com/booksiyideEdward/bioen437-stochastic-platform>

## Overview and how to run

How much can molecule counts differ between cells that start with the same reactants? This local browser application lets a biologist follow one reaction history or measure the spread across independent histories.

Install Python 3.11. Open run_platform.command on macOS, run_platform.bat on Windows, or ./run_platform.sh on Linux. The first launch needs internet access for the app packages. In Model, click Check model on the preloaded example. In Run, choose Single run or Ensemble and click Run simulation. Open Results to inspect or download the completed experiment.

## What was built

| Course feature | Where to use it |
| --- | --- |
| 3.1 · Model language | Model accepts typed or uploaded text and examples. Check model lists initial counts, fixed species, reactions and corrections by line. |
| 3.2 · Direct method | Run follows individual firings through the chosen end time. |
| 3.3 · Plotting | Results draws steps for selected species. Every plotted view has a PNG download. |
| 3.4 · Data output | Download CSV records the initial state and post-firing counts at the actual event times. |
| 3.5 · Ensembles | Run sets the sample size, grid spacing and overlay count. Results shows a mean line, a sample-SD band, optional step paths and the gridded CSV. |
| 3.6 · Reproducibility | Run accepts a seed or chooses one. Results saves the seed, model and settings together. |
| 3.7 · Antimony | Model and Results export named reactions with explicit propensities and fixed species in a unit-volume compartment. |

## How it works

The Gillespie direct method computes a firing rate for each reaction from the current counts. For two identical reactants the number of distinct pairs is A(A−1)/2. Fixed reactants contribute to the rate and keep their counts after a firing. The sum of the rates, a₀, sets the clock. If it vanishes, the state holds through the end time. Otherwise one uniform draw gives the wait −ln(u₁)/a₀. Another draw sets a threshold u₂a₀. The first cumulative rate above it identifies the reaction. The simulator records its post-firing state if the event falls at or before the end.

Each ensemble path uses its own PCG64 stream derived from the master seed. At each grid time, the sampler finds the last firing at or before that time. A firing exactly on the grid counts. Across these sampled counts we take the arithmetic mean and the sample standard deviation with denominator N−1 for the variance. The shaded band describes variation among paths.

## Validation

### V1 · Birth–death fluctuations

For this model the final count has a Poisson distribution, whose variance equals its mean. The histogram overlays the finite-time Poisson prediction. At both horizons the ratio interval includes one (1,000 paths per horizon, seed 437). The interval uses the large-sample Poisson approximation recorded in the validation summary.

| End time | Mean count | Sample variance | Variance / mean (95% CI) | Difference from one | Runtime |
| --- | --- | --- | --- | --- | --- |
| 100 | 100.663 | 99.499 | 0.9884 (0.9007–1.0761) | 1.16% | 1.97 s |
| 200 | 100.255 | 101.065 | 1.0081 (0.9204–1.0958) | 0.81% | 4.01 s |

### V2 and V2b · Independent Tellurium comparison

We changed the rule after the exploratory run. Adjacent times share paths, so even random splits of one pool often failed. The audit uses mean curves alone because each SD split needs a new bootstrap. We fixed the seeds and rule before generating confirmatory data. With 500 runs per simulator, 9,999 whole-run shuffles estimate how often chance gives an equally extreme maximum mean (M) or SD (S) gap across species and positive times. S uses a pooled delta-method standard error. Both p-values must reach 0.01. M detected both rate errors. Exported rates were checked at matching states including fixed species, with relative tolerance 1e-12 and exact zeros.

| Evidence | V2 · conversion chain | V2b · binding and dimerization |
| --- | --- | --- |
| Old rule · each mean and SD curve needs ≥90% within ±2 and absolute average z < 0.5 | FAIL · B SD (average z -0.513) | FAIL · A mean (average z +0.607), B SD (88% inside), C SD (88% inside), D mean (average z -0.802) |
| False alarms · mean rule alone | 3,615/9,999 (36.15%) | 6,152/9,999 (61.53%) |
| Exploratory p(M) / p(S) | 0.0998 / 0.1437 | 0.2605 / 0.0133 |
| Confirmatory p(M) / p(S) | 0.0696 / 0.8505 · PASS | 0.6049 / 0.6654 · PASS |
| Largest mean gap M (null 95th) | 3.545 at B, t = 91 (null 3.652) | 2.687 at D, t = 53 (null 3.631) |
| Largest SD gap S (null 95th) | 2.576 at A, t = 77.5 (null 3.699) | 2.763 at A, t = 1 (null 3.669) |
| Diagnostic coverage · mean / SD within ±2 | 94.25% / 97.50% | 91.75% / 94.75% |
| Control · omit the pair factor ½ | — | k3 = 0.001, M = 54.52, p(M) / p(S) = 0.0001 / 0.0006 |
| Control · raise the binding rate 10% | — | k1 = 0.0011, M = 8.85, p(M) / p(S) = 0.0001 / 0.7848 |
| Export · max relative rate error (200 states/model) | 0, 1 zero rate matched | 2.11e-16, 3 zero rates matched |

### V3 · Seed replay and parser checks

Seed 440 reproduced every event time, count and CSV hash. Seed 441 changed the path and hash. Replaying the 20-run ensemble reproduced its mean and SD exactly (7/7 seed checks passed). The parser accepted the course example and identified the expected lines in 3/3 required broken models.

## Known limitations

The input language supports mass-action reactions with up to two reactant molecules. It has no arbitrary rate expressions, event triggers or SBML export. Users supply physically consistent units. When a grid ends before the requested time, the last CSV row gives the last grid measurement.

Long trajectories and large ensembles can hit firing, history or overlay limits. When practical, the app streams ensemble mean and variance instead of keeping all individual grid samples. An interrupted experiment produces no completed result. The stochastic evidence covers the tested models, settings and moments. A passing test cannot establish agreement for every possible network.

Windows launch instructions are provided. The launcher still needs a Windows test, and an independent first-time biologist has yet to complete the usability trial in the specification.

## Deviations from the specification

Python, Streamlit and Matplotlib replace TypeScript, Vite and Plotly so the student can read and explain the implementation and validate it in the same language as Tellurium. The launcher still opens a browser. Python and the app packages must be installed locally for first use. A local Streamlit process executes the model in place of the browser Web Worker. Progress updates allow Streamlit’s top-right Stop control to interrupt a running ensemble.

A Help tab joins the specified Model, Run, Results and Validation panels. The Results selector, plots and CSVs cover floating species. Model and Antimony retain fixed species and their counts. Grid spacing must fit within the time horizon. The endpoint calculation includes a small tolerance for decimal roundoff, and explicit size bounds protect memory. The parser also reserves Antimony keywords so accepted model names can be exported and loaded.

The reference upload contains individual gridded runs, species, grid and provenance in an NPZ bundle. A summary CSV alone cannot support whole-run resampling. The reference generator samples variable-step event histories because a same-seed check found differences in RoadRunner’s native fixed-grid output. The submitted specification left the numerical V2 threshold open. The revised decision rule and the archived exploratory results are reported together above.

V4–V5 belong to the graduate events extension; this undergraduate platform implements V1–V3 as specified in Section 4.

## Who did what

This is a solo project. AI assistants implemented the code from the student's specification and design, while the student directed, reviewed and validated the work.

## Figures

![Model entry](figures/platform.png)

**Model entry.** The built-in example in the running application. Check model opens the species and reaction tables.

![V1 · Final molecule counts](figures/v1.png)

**V1 · Final molecule counts.** Bars show the fraction of paths at each count. The Poisson curves use the exact mean at the indicated end time.

![V2 · Conversion chain](figures/v2.png)

**V2 · Conversion chain.** Solid and dashed mean curves share the left panels with bands of one sample SD. Right panels show pointwise platform-minus-Tellurium differences. The mean standard error is √(s₁²/N + s₂²/N), where s₁ and s₂ are the platform and Tellurium SDs. SD uncertainty uses 1,000 complete-path bootstrap draws per simulator. About 5% of pointwise z values may fall outside ±2 in clusters. Persistent systematic disagreement will trigger debugging; isolated deviations are expected across many correlated grid points.

![V2b · Course example with dimerization](figures/v2b.png)

**V2b · Course example with dimerization.** B and C trade molecules in the binding reaction, so their mean differences mirror each other. Both simulators conserve B + C on the sampled paths. The SD z curves use whole-path bootstrap uncertainty.

![V3 · Replay of a single trajectory](figures/v3.png)

**V3 · Replay of a single trajectory.** The pale dashed replay lies on the first run. The dotted path uses a different seed.

![Parser diagnostics](figures/parser.png)

**Parser diagnostics.** The expected examples exercise a missing rate, a negative count and a reaction with too many reactants.
