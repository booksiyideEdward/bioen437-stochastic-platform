from pathlib import Path

import pytest

from stochsim.model import MAX_COUNT, ModelError, compile_model
from stochsim.parser import parse_model


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def issues_for(text):
    with pytest.raises(ModelError) as failure:
        parse_model(text)
    return failure.value.issues


def test_section2_example():
    model = parse_model((EXAMPLES / "section2_example.txt").read_text())
    assert [(s.name, s.initial, s.boundary) for s in model.species] == [
        ("A", 100, False), ("B", 50, False), ("C", 0, False),
        ("D", 0, False), ("X", 10, True),
    ]
    assert [r.name for r in model.reactions] == ["J1", "J2", "J3", "J4", "J5", "J6"]
    assert model.reactions[0].products == (("C", 1),)
    assert model.reactions[2].reactants == (("A", 2),)
    compiled = compile_model(model)
    assert compiled.initial == (100, 50, 0, 0, 10)
    assert compiled.species == ("A", "B", "C", "D")
    assert compiled.channels == ((0.001, 0, 1), (0.1, 2, -1), (0.0005, 0, 0),
                                 (2, -1, -1), (0.05, 3, -1), (0.2, 4, -1))
    assert compiled.updates == (((0, -1), (1, -1), (2, 1)),
                                ((2, -1), (0, 1), (1, 1)),
                                ((0, -2), (3, 1)), ((0, 1),), ((3, -1),), ((0, 1),))
    assert not model.warnings


@pytest.mark.parametrize("file, line, symbol, fragment", [
    ("broken_missing_parameter", 2, "kd", "No value"),
    ("broken_negative_count", 3, "A", "values cannot be negative"),
    ("broken_three_reactants", 1, "A + B + C", "at most two"),
    ("broken_missing_semicolon", 1, ";", "exactly one"),
    ("broken_missing_arrow", 1, "->", "exactly one"),
    ("broken_noninteger_count", 2, "A", "whole number"),
    ("broken_duplicate_assignment", 4, "A", "lines 2 and 4"),
    ("broken_name_conflict", 2, "A", "both a species"),
    ("broken_numeric_rate", 1, "0.1", "rate must be a name"),
    ("broken_unknown_character", 2, "&", "Unrecognized"),
])
def test_broken_examples(file, line, symbol, fragment):
    text = (EXAMPLES / (file + ".txt")).read_text()
    issue, = issues_for(text)
    assert (issue.line, issue.symbol, issue.text) == (line, symbol, text.splitlines()[line - 1])
    assert fragment in issue.message
    assert issue.hint
    if symbol == "0.1":
        assert "k1 = 0.1 on its own line, then write ; k1" in issue.hint


@pytest.mark.parametrize("left", ["A + A", "2A", "2 A"])
def test_integer_coefficients_and_repeated_terms(left):
    model = parse_model(f"{left} -> A + A + 2A; k # one statement\nk=1\nA=3")
    reaction, = model.reactions
    assert reaction.reactants == (("A", 2),)
    assert reaction.products == (("A", 4),)


def test_fixed_species_applies_to_earlier_and_later_reactions():
    model = parse_model("X + A -> X; k\n-> 2 $ X; k\nX -> A; k\nX=5\nA=2\nk=1")
    assert [s.name for s in model.species] == ["X", "A"]
    compiled = compile_model(model)
    assert compiled.species == ("A",)
    assert compiled.initial == (2, 5)
    assert compiled.channels == ((1, 1, 0), (1, -1, -1), (1, 1, -1))
    assert compiled.updates == (((0, -1),), (), ((0, 1),))


def test_autonames_skip_later_explicit_names_and_assignments():
    model = parse_model("-> A; k\nJ2: A -> J1; k\n-> J1; k\nk=2\nJ1=3\nA=0\nJ3=2")
    assert [r.name for r in model.reactions] == ["J4", "J2", "J5"]
    warning, = model.warnings
    assert (warning.line, warning.symbol) == (7, "J3")


def test_multiple_errors_in_source_order_with_original_text():
    text = "# Header\r\n\tA -> B; k # comment\r\nA=-3\r\nW=1\r\nW=2"
    issues = issues_for(text)
    assert [(i.line, i.symbol) for i in issues] == [(2, "B"), (2, "k"), (3, "A"), (5, "W")]
    assert issues[0].text == "\tA -> B; k # comment"
    assert all(i.hint and i.message for i in issues)


@pytest.mark.parametrize("value, count", [("00100", 100), ("1e3", 1000), ("100.0", 100),
                                            ("1.e+2", 100), (".0e-12", 0), (str(MAX_COUNT), MAX_COUNT)])
def test_exact_species_counts(value, count):
    model = parse_model(f"A={value}\nk=.02e+1\n-> A; k")
    assert model.species[0].initial == count
    assert model.rates["k"] == 0.2


@pytest.mark.parametrize("value", ["10.5", "9007199254740990.9", "1e-600",
                                   str(MAX_COUNT + 1), "1e900", "1e" + "9" * 500])
def test_counts_reject_out_of_range_and_nonintegral_values(value):
    issue, = issues_for(f"A={value}\nA -> ; k\nk=1")
    assert (issue.line, issue.symbol) == (1, "A")


@pytest.mark.parametrize("value", ["nan", "+1", "-1", "Inf", "1e999", "1e-999", "1.e", "1_000"])
def test_bad_rate_values(value):
    issue, = issues_for(f"-> A; k\nA=0\nk={value}")
    assert (issue.line, issue.symbol) == (3, "k")


@pytest.mark.parametrize("term", ["0A", "02A", "3 A", "2 A + $B", "A + $A + A",
                                  "A +", "A B", "-1 A", "9" * 5000 + "A"])
def test_invalid_reactants(term):
    issues = issues_for(f"{term} -> B; k\nA=2\nB=2\nk=1")
    assert issues[0].line == 1


@pytest.mark.parametrize("term", [f"{MAX_COUNT + 1} A", f"{MAX_COUNT} A + A"])
def test_product_range(term):
    issue, = issues_for(f"-> {term}; k\nA=0\nk=0")
    assert (issue.line, issue.symbol) == (1, "A")


@pytest.mark.parametrize("name", ["time", "model", "DNA", "True", "avogadro", "exp", "rateOf",
                                  "piecewise", "length", "default_compartment", "__main"])
def test_reserved_identifiers_in_all_roles(name):
    text = f"{name}: A -> B; {name}\nA=1\nB=0\n{name}=1"
    assert any(i.symbol == name and "reserves" in i.message for i in issues_for(text))
    assert issues_for(f"-> {name}; k\n{name}=1\nk=1")[0].line == 1


def test_names_are_case_sensitive():
    model = parse_model("time2 -> Time; K\nTime -> A; k\nTime=1\ntime2=2\nA=0\nk=3\nK=4")
    assert [s.initial for s in model.species] == [2, 1, 0]
    assert model.rates == {"K": 4, "k": 3}


@pytest.mark.parametrize("name,value", [("k1", "0.1"), ("A", "10")])
def test_trailing_assignment_semicolon_is_one_targeted_error(name, value):
    other = "A = 10" if name == "k1" else "k1 = 0.1"
    line = f"{name} = {value};  # copied from Antimony"
    issue, = issues_for(f"A -> ; k1\n{other}\n{line}")
    assert (issue.line, issue.symbol, issue.text) == (3, name, line)
    assert "assignment must not end with a semicolon" in issue.message
    assert "Remove the ;" in issue.hint


@pytest.mark.parametrize("text, line, symbol", [
    ("\n# only comments", 1, "->"), ("A=1", 1, "->"),
    ("R: -> A; k\nR: A -> ; k\nA=1\nk=1", 2, "R"),
    ("A=1\nk=2\nA: -> A; k", 3, "A"),
    ("R: -> A; k\nA=1\nk=1\nR=2", 4, "R"),
    ("SBO: -> A; k\nA=1\nk=2", 1, "SBO"),
    ("A -> B: C; k", 1, ":"),
    ("A -> : B; k", 1, ":"),
    ("R: A -> B: C; k", 1, ":"),
    ("-> A; k; k\nA=1\nk=2", 1, ";"),
    ("A -> -> B; k", 1, "->"),
    ("-> A; k more\nA=1\nk=1", 1, "k more"),
    ("-> A; k\nA=1\nk=1\nk=2", 4, "k"),
])
def test_statement_and_namespace_errors(text, line, symbol):
    issue = issues_for(text)[0]
    assert (issue.line, issue.symbol) == (line, symbol)


def test_firing_with_no_species_and_both_sides_empty():
    model = parse_model("\tk=0\n-> ; k")
    assert not model.species
    compiled = compile_model(model)
    assert compiled.channels == ((0.0, -1, -1),)
    assert compiled.updates == ((),)


@pytest.mark.parametrize("file, rates", [
    ("v1_birth_death", {"ks": 10, "kd": .1}),
    ("v2_chain", {"ks": 2, "k1": .2, "k2": .1}),
])
def test_validation_input_models(file, rates):
    model = parse_model((EXAMPLES / (file + ".txt")).read_text())
    assert model.rates == rates
    assert all(s.initial == 0 for s in model.species)
