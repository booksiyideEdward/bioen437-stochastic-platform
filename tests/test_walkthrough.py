"""The offline walkthrough page must show the current source code, with real line numbers."""

import importlib.util
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "walkthrough" / "index.html"


def load_build():
    spec = importlib.util.spec_from_file_location("walkthrough_build", ROOT / "walkthrough" / "build.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def embedded_data():
    text = PAGE.read_text(encoding="utf-8")
    match = re.search(r'<script type="application/json" id="wt-data">(.*?)</script>', text, re.S)
    assert match, "walkthrough/index.html has no embedded data block"
    return json.loads(match.group(1))


def test_code_panels_match_the_current_source():
    # snippets() stops with an error if an anchor no longer matches the source.
    current = load_build().snippets()
    assert embedded_data()["code"] == current, "Rebuild the page: python walkthrough/build.py"
    for name, snippet in current.items():
        source = (ROOT / snippet["file"]).read_text(encoding="utf-8").splitlines()
        first, count = snippet["start"], len(snippet["lines"])
        assert source[first - 1:first - 1 + count] == snippet["lines"], name
        last = first + count - 1
        for mark, numbers in snippet["marks"].items():
            assert numbers and all(first <= n <= last for n in numbers), (name, mark)
        for start, end, _label in snippet["folds"]:
            assert first <= start <= end <= last, (name, start, end)


@pytest.mark.slow
def test_page_is_rebuilt_from_current_code_and_results():
    # Recomputes every embedded run and checks it against report/validation_summary.json.
    assert PAGE.read_text(encoding="utf-8") == load_build().build()
