"""Build or verify the course report using saved evidence, without running simulations."""

import argparse
from html import escape
import json
from pathlib import Path

REPORT = Path(__file__).resolve().parents[1] / "report"


def pass_label(value):
    return "PASS" if value else "FAIL"


def p_values(test):
    return f"{test['M']['p_value']:.4f} / {test['S']['p_value']:.4f}"


def peak(stat):
    return f"{stat['observed']:.3f} at {stat['species']}, t = {stat['time']:g} (null {stat['null_q95']:.3f})"


def old_failures(exploratory):
    missed = []
    rule = exploratory["old_rule"]
    for species, metrics in exploratory["species"].items():
        for metric, stats in metrics.items():
            if stats["passed"]:
                continue
            reasons = []
            if stats["fraction_within_two"] < rule["minimum_fraction_within_two"]:
                reasons.append(f"{stats['fraction_within_two']:.0%} inside")
            if abs(stats["mean_z"]) >= rule["max_abs_mean_z"]:
                reasons.append(f"average z {stats['mean_z']:+.3f}")
            missed.append(f"{species} {metric.replace('sd', 'SD')} ({', '.join(reasons)})")
    return pass_label(exploratory["old_rule_passed"]) + " · " + ", ".join(missed)


def agreement_table(checks):
    comparisons = [checks[key] for key in ("v2", "v2b")]
    tests = [c["permutation"] for c in comparisons]
    explorations = [c["exploratory"] for c in comparisons]
    rule = explorations[0]["old_rule"]
    old_label = (f"Old rule · each mean and SD curve needs ≥{rule['minimum_fraction_within_two']:.0%} "
                 f"within ±{rule['pointwise_limit']:g} and absolute average z < {rule['max_abs_mean_z']:g}")
    rows = [["Evidence", "V2 · conversion chain", "V2b · binding and dimerization"],
            [old_label, *(old_failures(e) for e in explorations)]]
    cells = []
    for exploration in explorations:
        p = exploration["permutation"]
        old = p["old_mean_rule"]
        cells.append(f"{old['failures']:,}/{p['B']:,} ({old['false_alarm_rate']:.2%})")
    rows.extend([
        ["False alarms · mean rule alone", *cells],
        ["Exploratory p(M) / p(S)", *(p_values(e["permutation"]) for e in explorations)],
        ["Confirmatory p(M) / p(S)", *(p_values(p) + " · " + pass_label(p["passed"]) for p in tests)],
        ["Largest mean gap M (null 95th)", *(peak(p["M"]) for p in tests)],
        ["Largest SD gap S (null 95th)", *(peak(p["S"]) for p in tests)],
    ])
    cells = []
    for c in comparisons:
        coverage = []
        for metric in ("mean", "sd"):
            curves = [s[metric] for s in c["species"].values()]
            fraction = sum(s["within_two"] for s in curves) / sum(s["points"] for s in curves)
            coverage.append(f"{fraction:.2%}")
        cells.append(" / ".join(coverage))
    rows.append(["Diagnostic coverage · mean / SD within ±2", *cells])
    for parameter, case in checks["negative_controls"]["cases"].items():
        scale = case["perturbed"] / case["original"]
        description = "omit the pair factor ½" if parameter == "k3" else f"raise the binding rate {(scale-1):.0%}"
        test = case["permutation"]
        rows.append([f"Control · {description}", "—",
                     f"{parameter} = {case['perturbed']:g}, M = {test['M']['observed']:.2f}, "
                     f"p(M) / p(S) = {p_values(test)}"])
    cross = checks["propensity_check"]
    cells = []
    for key in ("v2", "v2b"):
        model = cross["models"][key]
        zeros = "matched" if model["exact_zeros_match"] else "mismatched"
        count = model["zero_rates_compared"]
        cells.append(f"{model['max_relative_difference']:.3g}, {count} zero "
                     f"{'rate' if count == 1 else 'rates'} {zeros}")
    rows.append([f"Export · max relative rate error ({cross['states_per_model']} states/model)", *cells])
    return rows


def pages(summary):
    c = summary["checks"]
    v1, v2, v3 = c["v1"], c["v2"], c["v3"]
    p = v2["permutation"]
    v1_table = [["End time", "Mean count", "Sample variance", "Variance / mean (95% CI)", "Difference from one", "Runtime"]]
    for case in v1["cases"]:
        lo, hi = case["ci95"]
        v1_table.append([f"{case['T']:g}", f"{case['mean']:.3f}", f"{case['sample_variance']:.3f}",
                         f"{case['variance_mean_ratio']:.4f} ({lo:.4f}–{hi:.4f})",
                         f"{case['percent_difference_from_one']:.2f}%", f"{case['runtime_seconds']:.2f} s"])
    checks_passed = sum(v3["checks"].values())
    parser = c["parser"]["cases"]
    broken = [r for r in parser if r["expected_line"] is not None]
    p1 = [
        ("h1", "Stochastic simulation of biochemical reaction networks"),
        ("byline", "Zhongwei Huang, BIOEN 437"),
        ("codelink", "https://github.com/booksiyideEdward/bioen437-stochastic-platform"),
        ("h2", "Overview and how to run"),
        ("p", "How much can molecule counts differ between cells that start with the same reactants? "
         "This local browser application lets a biologist follow one reaction history or measure the spread "
         "across independent histories."),
        ("p", "Install Python 3.11. Open run_platform.command on macOS, run_platform.bat on Windows, or "
         "./run_platform.sh on Linux. The first launch needs internet access for the app packages. In Model, click Check model "
         "on the preloaded example. In Run, choose Single run or Ensemble and click Run simulation. Open "
         "Results to inspect or download the completed experiment."),
        ("h2", "What was built"),
        ("table", [
            ["Course feature", "Where to use it"],
            ["3.1 · Model language", "Model accepts typed or uploaded text and examples. Check model lists initial counts, fixed species, reactions and corrections by line."],
            ["3.2 · Direct method", "Run follows individual firings through the chosen end time."],
            ["3.3 · Plotting", "Results draws steps for selected species. Every plotted view has a PNG download."],
            ["3.4 · Data output", "Download CSV records the initial state and post-firing counts at the actual event times."],
            ["3.5 · Ensembles", "Run sets the sample size, grid spacing and overlay count. Results shows a mean line, a sample-SD band, optional step paths and the gridded CSV."],
            ["3.6 · Reproducibility", "Run accepts a seed or chooses one. Results saves the seed, model and settings together."],
            ["3.7 · Antimony", "Model and Results export named reactions with explicit propensities and fixed species in a unit-volume compartment."],
        ]),
        ("h2", "How it works"),
        ("p", "The Gillespie direct method computes a firing rate for each reaction from the current counts. "
         "For two identical reactants the number of distinct pairs is A(A−1)/2. Fixed reactants contribute "
         "to the rate and keep their counts after a firing. The sum of the rates, a₀, sets the clock. "
         "If it vanishes, the state holds through the end time. Otherwise one uniform draw gives the wait "
         "−ln(u₁)/a₀. Another draw sets a threshold u₂a₀. The first cumulative rate above it identifies "
         "the reaction. The simulator records its post-firing state if the event falls at or before the end."),
        ("p", "Each ensemble path uses its own PCG64 stream derived from the master seed. At each grid time, "
         "the sampler finds the last firing at or before that time. A firing exactly on the grid counts. "
         "Across these sampled counts we take the arithmetic mean and the sample standard deviation "
         "with denominator N−1 for the variance. The shaded band describes variation among paths."),
    ]
    p2 = [
        ("h2", "Validation"),
        ("h3", "V1 · Birth–death fluctuations"),
        ("p", f"For this model the final count has a Poisson distribution, whose variance equals its mean. "
         f"The histogram overlays the finite-time Poisson prediction. At both horizons the ratio interval "
         f"includes one ({v1['N']:,} paths per horizon, seed {v1['seed']}). The interval uses the large-sample "
         "Poisson approximation recorded in the validation summary."),
        ("table", v1_table),
        ("h3", "V2 and V2b · Independent Tellurium comparison"),
        ("p", f"We changed the rule after the exploratory run. Adjacent times share paths, so even random splits "
         f"of one pool often failed. The audit uses mean curves alone because each SD split needs a new bootstrap. "
         f"We fixed the seeds and rule before generating confirmatory data. With {v2['N']} runs per simulator, "
         f"{p['B']:,} whole-run shuffles estimate how often chance gives an equally extreme maximum mean (M) "
         f"or SD (S) gap across species and positive times. S uses a pooled delta-method standard error. Both "
         f"p-values must reach {p['alpha']}. M detected both rate errors. Exported rates were checked at matching "
         f"states including fixed species, with relative tolerance {c['propensity_check']['relative_tolerance']:g} and exact zeros."),
        ("table", agreement_table(c)),
        ("h3", "V3 · Seed replay and parser checks"),
        ("p", f"Seed {v3['seeds'][0]} reproduced every event time, count and CSV hash. Seed {v3['seeds'][2]} "
         f"changed the path and hash. Replaying the {v3['N']}-run ensemble reproduced its mean and SD exactly "
         f"({checks_passed}/{len(v3['checks'])} seed checks passed). The parser accepted the course example and "
         f"identified the expected lines in {sum(r['passed'] for r in broken)}/{len(broken)} required broken models."),
    ]
    p3 = [
        ("h2", "Known limitations"),
        ("p", "The input language supports mass-action reactions with up to two reactant molecules. It has no "
         "arbitrary rate expressions, event triggers or SBML export. Users supply physically consistent units. "
         "When a grid ends before the requested time, the last CSV row gives the last grid measurement."),
        ("p", "Long trajectories and large ensembles can hit firing, history or overlay limits. When practical, "
         "the app streams ensemble mean and variance instead of keeping all individual grid samples. An "
         "interrupted experiment produces no completed result. The stochastic evidence covers the tested models, "
         "settings and moments. A passing test cannot establish agreement for every possible network."),
        ("p", "Windows launch instructions are provided. The launcher still needs a Windows test, and an "
         "independent first-time biologist has yet to complete the usability trial in the specification."),
        ("h2", "Deviations from the specification"),
        ("p", "Python, Streamlit and Matplotlib replace TypeScript, Vite and Plotly so the student can read "
         "and explain the implementation and validate it in the same language as Tellurium. The launcher "
         "still opens a browser. Python and the app packages must be installed locally for first use. "
         "A local Streamlit process executes the model in place of the browser Web Worker. Progress updates "
         "allow Streamlit’s top-right Stop control to interrupt a running ensemble."),
        ("p", "A Help tab joins the specified Model, Run, Results and Validation panels. The Results selector, "
         "plots and CSVs cover floating species. Model and Antimony retain fixed species and their counts. "
         "Grid spacing must fit within the time horizon. The endpoint calculation includes a small tolerance "
         "for decimal roundoff, and explicit size bounds protect memory. The parser also reserves Antimony "
         "keywords so accepted model names can be exported and loaded."),
        ("p", "The reference upload contains individual gridded runs, species, grid and provenance in an NPZ "
         "bundle. A summary CSV alone cannot support whole-run resampling. The reference generator samples "
         "variable-step event histories because a same-seed check found differences in RoadRunner’s native "
         "fixed-grid output. The submitted specification left the numerical V2 threshold open. The revised "
         "decision rule and the archived exploratory results are reported together above."),
        ("p", "V4–V5 belong to the graduate events extension; this undergraduate platform implements V1–V3 as specified in Section 4."),
        ("h2", "Who did what"),
        ("p", "This is a solo project. AI assistants implemented the code from the student's specification and design, while the student directed, reviewed and validated the work."),
    ]
    figs = [
        [("h2", "Figures"), ("figure", ("figures/platform.png", "Model entry",
          "The built-in example in the running application. Check model opens the species and reaction tables.")),
         ("figure", (v1["figure"], "V1 · Final molecule counts",
          "Bars show the fraction of paths at each count. The Poisson curves use the exact mean at the indicated end time."))],
        [("figure", (v2["figure"], "V2 · Conversion chain",
          f"Solid and dashed mean curves share the left panels with bands of one sample SD. Right panels show pointwise "
          f"platform-minus-Tellurium differences. The mean standard error is √(s₁²/N + s₂²/N), where s₁ and s₂ are "
          f"the platform and Tellurium SDs. SD uncertainty uses "
          f"{v2['bootstrap_resamples_per_simulator']:,} complete-path bootstrap draws per simulator. About 5% of "
          "pointwise z values may fall outside ±2 in clusters. Persistent systematic disagreement will trigger debugging; "
          "isolated deviations are expected across many correlated grid points."))],
        [("figure", (c["v2b"]["figure"], "V2b · Course example with dimerization",
          "B and C trade molecules in the binding reaction, so their mean differences mirror each other. "
          "Both simulators conserve B + C on the sampled paths. The SD z curves use whole-path bootstrap uncertainty."))],
        [("figure", (v3["figure"], "V3 · Replay of a single trajectory",
          "The pale dashed replay lies on the first run. The dotted path uses a different seed.")),
         ("figure", (c["parser"]["figure"], "Parser diagnostics",
          "The expected examples exercise a missing rate, a negative count and a reaction with too many reactants."))],
    ]
    return [p1, p2, p3, *figs]


STYLE = """
@page { size: Letter; margin: .59in .72in .61in; @bottom-right { content: counter(page); font: 9pt sans-serif; color: #596a70; } }
* { box-sizing: border-box; }
body { margin: 0; font: 10.5pt/1.36 'Helvetica Neue', Arial, sans-serif; color: #182a31; }
h1, h2, h3, p, figure { margin: 0; }
h1 { font: bold 27pt/1.1 Georgia, serif; max-width: 6.9in; margin: 0 0 6pt; color: #193b45; }
.byline { color: #43575c; margin: 0 0 3pt; font-weight: bold; }
.codelink { color: #43575c; margin: 0 0 14pt; }
.codelink a { color: #1f5f99; text-decoration: none; }
h2 { font: bold 16pt/1.15 Georgia, serif; color: #184e5b; margin: 12pt 0 4pt; }
h3 { font-size: 11pt; color: #244a54; margin: 9pt 0 3pt; }
section > :first-child { margin-top: 0; }
p { margin-bottom: 5pt; }
table { border-collapse: collapse; width: 100%; margin: 6pt 0; font-size: 9.3pt; line-height: 1.23; }
th, td { text-align: left; padding: 3.3pt 4.5pt; vertical-align: top; border-bottom: .55pt solid #becdd0; }
th { background: #e4edf0; border-top: 1.1pt solid #47666e; }
td:first-child { font-weight: 600; }
tr { break-inside: avoid; }
section { break-before: page; }
section:first-of-type { break-before: auto; }
figure { margin-bottom: 14pt; break-inside: avoid; }
img { display: block; width: 100%; height: auto; max-height: 7.85in; object-fit: contain; }
figcaption { font-size: 10pt; line-height: 1.38; margin: 5pt 0; }
figcaption strong { color: #184e5b; }
@media screen { html { background: #e6ecee; } body { padding: 1rem; } section {
  background: white; max-width: 8.5in; margin: 0 auto 1rem; padding: .52in .72in; } }
"""


def render(block):
    kind, value = block
    if kind == "table":
        md = ["| " + " | ".join(row) + " |" for row in value]
        md.insert(1, "| " + " | ".join(["---"] * len(value[0])) + " |")
        html = []
        for i, row in enumerate(value):
            cell = "td" if i else "th"
            html.append("<tr>" + "".join(f"<{cell}>{escape(s)}</{cell}>" for s in row) + "</tr>")
        return "\n".join(md), "<table><thead>" + html[0] + "</thead><tbody>" + "".join(html[1:]) + "</tbody></table>"
    if kind == "figure":
        path, title, caption = value
        if not (REPORT / path).is_file():
            raise FileNotFoundError(REPORT / path)
        return (f"![{title}]({path})\n\n**{title}.** {caption}",
                f'<figure><img src="{escape(path)}" alt="{escape(title)}"><figcaption><strong>'
                f'{escape(title)}.</strong> {escape(caption)}</figcaption></figure>')
    if kind == "byline":
        return value, f'<p class="byline">{escape(value)}</p>'
    if kind == "codelink":
        return (f"Code: <{value}>",
                f'<p class="codelink">Code: <a href="{escape(value)}">{escape(value)}</a></p>')
    prefix = {"h1": "# ", "h2": "## ", "h3": "### ", "p": ""}[kind]
    return prefix + value, f"<{kind}>{escape(value)}</{kind}>"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail if a figure is missing or either report differs from the current JSON.")
    args = parser.parse_args()
    summary = json.loads((REPORT / "validation_summary.json").read_text(encoding="utf-8"))
    markdown, html = [], []
    for page in pages(summary):
        md_blocks, html_blocks = zip(*(render(b) for b in page))
        markdown.append("\n\n".join(md_blocks))
        html.append("<section>\n" + "\n".join(html_blocks) + "\n</section>")
    files = {
        "report.md": "\n\n".join(markdown) + "\n",
        "report.html": '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
                       '<title>Stochastic simulation of biochemical reaction networks</title>'
                       '<meta name="viewport" content="width=device-width, initial-scale=1">'
                       '<style>' + STYLE + '</style></head><body>\n' + "\n".join(html) + '\n</body></html>\n',
    }
    for filename, content in files.items():
        target = REPORT / filename
        if args.check:
            if not target.is_file() or target.read_text(encoding="utf-8") != content:
                raise SystemExit(f"{filename} differs from the report built from validation_summary.json.")
        else:
            target.write_text(content, encoding="utf-8")
    print("Report matches the validation summary." if args.check else "Wrote report/report.md and report/report.html.")


if __name__ == "__main__":
    main()
