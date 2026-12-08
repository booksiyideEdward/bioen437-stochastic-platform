"""Exercise the browser workflow through Streamlit's widget interface."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from stochsim import ModelError, parse_model


ROOT = Path(__file__).resolve().parents[1]


def start_app():
    app = AppTest.from_file(ROOT / "app.py", default_timeout=15).run()
    assert not app.exception
    assert not app.error
    return app


def check_downloads(app):
    results = app.tabs[2]
    assert results.get("imgs"), "the trajectory or ensemble plot should be visible"
    downloads = results.get("download_button")
    assert {button.proto.label for button in downloads} == {
        "Download CSV", "Download PNG", "Download settings", "Download Antimony",
    }
    assert all(button.proto.url for button in downloads)


def test_default_model_single_and_ensemble_workflow():
    app = start_app()
    assert [tab.label for tab in app.tabs] == ["Model", "Run", "Results", "Validation", "Help"]
    assert app.button(key="simulate").disabled
    app.button(key="check").click().run()
    assert not app.exception and not app.error
    species_table, reactions_table = [table.value for table in app.tabs[0].dataframe]
    assert list(species_table["Species"]) == ["A", "B", "C", "D", "X"]
    assert species_table.iloc[-1]["Fixed"]
    assert reactions_table.iloc[2]["Propensity"] == "k3*A*(A-1)/2"

    app.number_input(key="end").set_value(1.25)
    app.text_input(key="seed").set_value("437")
    app.button(key="simulate").click().run()
    assert not app.exception and not app.error
    assert app.multiselect(key="plotted_species").value == ["A", "B", "C", "D"]
    assert "437" in " ".join(m.value for m in app.tabs[2].markdown)
    check_downloads(app)

    app.radio(key="mode").set_value("Ensemble").run()
    app.number_input(key="keep").set_value(5).run()
    app.number_input(key="n").set_value(12).run()
    assert app.number_input(key="keep").value == 5
    app.number_input(key="n").set_value(4).run()
    assert app.number_input(key="keep").value == 4
    app.number_input(key="dt").set_value(0.5)
    app.number_input(key="keep").set_value(2)
    app.button(key="simulate").click().run()
    assert not app.exception and not app.error
    assert any("3 grid points · last grid time = 1" in c.value for c in app.caption)
    assert "4 runs" in " ".join(m.value for m in app.tabs[2].markdown)
    assert list(app.tabs[2].dataframe[0].value.columns) == ["Species", "Mean", "Sample SD"]
    check_downloads(app)
    app.multiselect(key="plotted_species").set_value(["B"]).run()
    check_downloads(app)

    app.text_area(key="editor").set_value("-> A; k\nA=1\nk=0").run()
    assert not app.exception
    assert app.button(key="simulate").disabled
    assert not app.tabs[2].get("download_button")
    assert any("previous results were cleared" in i.value for i in app.info)


def test_each_broken_example_shows_its_lines_text_and_hints():
    app = start_app()
    for file in sorted((ROOT / "examples").glob("broken_*.txt")):
        text = file.read_text(encoding="utf-8")
        label = "Broken example · " + file.stem.removeprefix("broken_").replace("_", " ")
        app.selectbox(key="example").select(label).run()
        assert app.text_area(key="editor").value == text
        app.button(key="check").click().run()
        assert not app.exception and app.button(key="simulate").disabled
        with pytest.raises(ModelError) as failure:
            parse_model(text)
        tab = app.tabs[0]
        assert [e.value for e in tab.error] == [f"Line {i.line} · {i.message}" for i in failure.value.issues]
        assert [code.value for code in tab.code] == [i.text for i in failure.value.issues]
        assert all(i.hint in [c.value for c in tab.caption] for i in failure.value.issues)


def test_validation_tab_runs_a_live_check():
    app = start_app()
    # V1–V3 come first; the extra evidence is folded into one expander.
    assert [e.label for e in app.tabs[3].expander] == [
        "V1 · Steady-state spread", "V2 · Agreement with Tellurium",
        "V3 · Seed reproducibility", "Additional checks · V2b and parser",
    ]
    assert len([c for c in app.caption if "Included reference generated" in c.value]) == 2
    app.button(key="check_parser").click().run()
    assert not app.exception and not app.error
    assert any(status.value == "PASS" for status in app.tabs[3].success)
    assert app.tabs[3].get("imgs")
    assert app.tabs[3].get("download_button")[0].proto.url
