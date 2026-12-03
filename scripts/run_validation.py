"""Run every live check and regenerate the evidence used by the report."""

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".cache" / "mpl"))

from stochsim import __version__
from stochsim.plotting import figure_png
from stochsim.validation import (CHECK_NAMES, COMPARISONS, REFERENCE, exploratory_comparison,
                                 negative_controls, run_check)


def main():
    report = ROOT / "report"
    figures = report / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    checks = {}
    for name in CHECK_NAMES:
        print(f"Running {name.upper()} …", flush=True)
        result = run_check(name)
        filename = f"{name}.png"
        (figures / filename).write_bytes(figure_png(result.figure))
        checks[name] = {**result.summary, "figure": f"figures/{filename}"}
        if name in COMPARISONS:
            checks[name]["exploratory"] = exploratory_comparison(name)
        status = "PASS" if result.summary["passed"] else "FAIL"
        print(status, *result.lines, sep="\n", flush=True)
    checks["negative_controls"] = negative_controls()
    for parameter, case in checks["negative_controls"]["cases"].items():
        status = "PASS" if case["passed"] else "FAIL"
        print(f"{status} power check · {parameter} = {case['perturbed']}, "
              f"p_M = {case['permutation']['M']['p_value']:.4f}")
    propensity = json.loads((REFERENCE / "propensity_check.json").read_text(encoding="utf-8"))
    for name in COMPARISONS:
        if propensity["models"][name]["model_sha256"] != checks[name]["reference"]["model_sha256"]:
            raise ValueError("Export changed since propensity check. Run validation/propensity_check.py.")
    checks["propensity_check"] = propensity
    print("PASS" if propensity["passed"] else "FAIL", "export propensity check")
    summary = {"app_version": __version__, "generated_utc": datetime.now(timezone.utc).isoformat(),
               "passed": all(item["passed"] for item in checks.values()), "checks": checks}
    destination = report / "validation_summary.json"
    destination.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                           encoding="utf-8")
    print(f"Wrote {destination.relative_to(ROOT)} and {len(CHECK_NAMES)} figures.")
    return 0 if summary["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
