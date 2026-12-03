"""Parse the course model language, preserving source lines for diagnostics."""

from dataclasses import replace
from decimal import Decimal, InvalidOperation
import math
import re

from .model import MAX_COUNT, Issue, Model, ModelError, Reaction, Side, Species

ID = r"[A-Za-z_][A-Za-z0-9_]*"
NUMBER = r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
TERM = re.compile(rf"(?:(?P<count>[0-9]+)[ \t]*)?(?P<fixed>\$[ \t]*)?(?P<name>{ID})")

# Antimony 3.3.0: lexer tokens (antimony.ypp), functions/constants
# (registry.cpp), and the implicit module, compartment and units (module.cpp).
# Antimony checks these names case-sensitively.
RESERVED = frozenset("""
module model end species formula reaction DNA gene geneProduct operator compartment
has in is var const substanceOnly ext import event at after function unit delete
constraint maximize minimize
abs acos arccos acosh arccosh acot arccot acoth arccoth acsc arccsc acsch arccsch
asec arcsec asech arcsech asin arcsin arcsinh atan arctan atanh arctanh ceil ceiling
cos cosh cot coth csc csch delay exp factorial floor log ln log10 piecewise power pow
sqr sqrt rateOf root sec sech sin sinh tan tanh and not or xor eq equals geq gt
leq lt neq divide minus plus times quotient max min rem implies normal truncatedNormal
uniform exponential truncatedExponential gamma truncatedGamma poisson truncatedPoisson
bernoulli binomial cauchy chisquare laplace lognormal rayleigh
true True TRUE false False FALSE pi exponentiale avogadro time inf INF infinity NaN
nan NAN notanumber __main default_compartment substance volume area length time_unit extent
""".split())


class _Parser:
    def __init__(self, text: str):
        self.lines = re.split(r"\r\n|\n|\r", text)
        self.issues: list[Issue] = []
        # Values can precede or follow reactions. Save first-use and definition lines.
        self.species: dict[str, int] = {}
        self.fixed: set[str] = set()
        self.rates: dict[str, int] = {}
        self.reaction_names: dict[str, int] = {}
        self.definitions: dict[str, int] = {}
        self.values: dict[str, Decimal] = {}
        self.reactions: list[Reaction] = []

    def issue(self, line: int, symbol: str, message: str, hint: str):
        self.issues.append(Issue(line, symbol, message, hint, self.lines[line - 1]))

    def check_name(self, name: str, line: int, *, reaction_name=False):
        # SBO immediately followed by ':' is a special ontology token in Antimony.
        if name in RESERVED or (reaction_name and name.lower() == "sbo"):
            self.issue(line, name, f"Antimony reserves the name '{name}'.",
                       f"Choose another name, such as {name}_1, everywhere it appears.")

    def assignment(self, statement: str, line: int):
        name, _, value = statement.partition("=")
        name, value = name.strip(), value.strip()
        if not re.fullmatch(ID, name):
            self.issue(line, name, "The name to the left of = is invalid.",
                       "Start the name with a letter or underscore.")
            return
        self.check_name(name, line)
        if name in self.definitions:
            first = self.definitions[name]
            self.issue(line, name, f"'{name}' has assignments on lines {first} and {line}.",
                       "Keep one assignment for this name.")
        else:
            self.definitions[name] = line
        if value.startswith("-"):
            self.issue(line, name, f"'{name}': values cannot be negative.",
                       "Choose a value of zero or greater.")
        elif re.fullmatch(NUMBER + r"[ \t]*;", value):
            self.issue(line, name, "An assignment must not end with a semicolon.",
                       "Remove the ; at the end of the assignment.")
        elif not re.fullmatch(NUMBER, value):
            self.issue(line, name, f"'{name}' needs a decimal number on the right of =.",
                       "Enter a number such as 10, 0.25 or 1e-3.")
        else:
            try:
                number = Decimal(value)
            except InvalidOperation:
                self.issue(line, name, f"The number for '{name}' is outside the supported range.",
                           "Use a smaller exponent.")
            else:
                if self.definitions[name] == line:
                    self.values[name] = number

    def side(self, expression: str, line: int) -> Side:
        terms: dict[str, int] = {}
        if not expression.strip():
            return ()
        for term in expression.split("+"):
            term = term.strip()
            match = TERM.fullmatch(term)
            if not match:
                self.issue(line, term or "+", f"Expected a species in the term '{term}'.",
                           "Write terms such as A, 2 A or $X. Put + between terms.")
                continue
            name = match["name"]
            self.check_name(name, line)
            self.species.setdefault(name, line)
            if match["fixed"]:
                self.fixed.add(name)
            digits = match["count"] or "1"
            if digits.startswith("0"):
                self.issue(line, digits, "A coefficient must start with a digit from 1 to 9.",
                           "Use a positive integer or omit the coefficient for one molecule.")
            elif len(digits) > len(str(MAX_COUNT)) or int(digits) + terms.get(name, 0) > MAX_COUNT:
                self.issue(line, name, f"The total coefficient of '{name}' is too large.",
                           f"Use a total coefficient of at most {MAX_COUNT}.")
            else:
                terms[name] = terms.get(name, 0) + int(digits)
        return tuple(terms.items())

    def reaction(self, statement: str, line: int):
        for token in ("->", ";"):
            if statement.count(token) != 1:
                self.issue(line, token, f"A reaction needs exactly one '{token}'.",
                           "Use the form A + B -> C; k1.")
        if statement.count("->") != 1 or statement.count(";") != 1:
            return
        equation, rate = (s.strip() for s in statement.split(";"))
        if "->" not in equation:
            self.issue(line, ";", "The semicolon must follow the products.",
                       "Move the arrow before the semicolon, as in A -> B; k1.")
            return

        left, right = equation.split("->")
        if ":" in right:
            self.issue(line, ":", "A reaction name must come before the reactants.",
                       "Place the name and colon at the beginning, as in R1: A -> B; k1.")
            return
        name = ""
        if ":" in left:
            name, left = (s.strip() for s in left.split(":", 1))
            if not re.fullmatch(ID, name):
                self.issue(line, name or ":", "The reaction name is invalid.",
                           "Start its name with a letter or underscore, or omit the name and colon.")
            elif name in self.reaction_names:
                first = self.reaction_names[name]
                self.issue(line, name, f"Reactions on lines {first} and {line} both use '{name}'.",
                           "Give each reaction its own name, or leave it unnamed.")
            else:
                self.check_name(name, line, reaction_name=True)
                self.reaction_names[name] = line

        reactants, products = self.side(left, line), self.side(right, line)
        if sum(n for _, n in reactants) > 2:
            self.issue(line, left.strip(), "A reaction can use at most two reactant molecules.",
                       "Check the coefficients, including those of fixed species.")

        if re.fullmatch(ID, rate):
            self.check_name(rate, line)
            self.rates.setdefault(rate, line)
        elif re.fullmatch(r"-?" + NUMBER, rate):
            self.issue(line, rate, "The rate must be a name.",
                       "Define k1 = 0.1 on its own line, then write ; k1.")
        else:
            self.issue(line, rate or ";", "Expected one rate name after the semicolon.",
                       "Write a name such as k1 and end the statement there.")
        self.reactions.append(Reaction(name, reactants, products, rate))

    def read_lines(self):
        for line, source in enumerate(self.lines, 1):
            statement = source.partition("#")[0].strip(" \t")
            if not statement:
                continue
            bad = re.search(r"[^A-Za-z0-9_ \t$+>;:=.\-]", statement)
            if bad:
                char = bad.group()
                self.issue(line, char, f"Unrecognized character '{char}'.",
                           "Use letters, digits and underscores for names, and + between species.")
                continue
            if "=" in statement and "->" not in statement:
                self.assignment(statement, line)
            else:
                self.reaction(statement, line)

    def check_uses(self):
        for name, first in self.species.items():
            if name in self.rates:
                line = max(first, self.rates[name])
                self.issue(line, name, f"'{name}' is used for both a species and a rate constant.",
                           "Give the rate constant and the species different names.")
        for name, first in self.reaction_names.items():
            other = [uses[name] for uses in (self.species, self.rates, self.definitions) if name in uses]
            if other:
                self.issue(max(first, min(other)), name,
                           f"The reaction name '{name}' also names a species or assigned value.",
                           "Rename the reaction or leave its name blank.")
        for uses, kind in ((self.species, "species"), (self.rates, "rate constant")):
            for name, first in uses.items():
                if name not in self.definitions:
                    self.issue(first, name, f"No value was assigned to the {kind} '{name}'.",
                               f"Add a separate line such as {name} = 1.")

    def build(self) -> Model:
        self.read_lines()
        self.check_uses()
        if not self.reactions and not self.issues:
            self.issue(1, "->", "The model needs at least one reaction.",
                       "Add a reaction such as -> A; k1 and assign values to A and k1.")

        warnings = []
        species = {}
        rates = {}
        for name, value in self.values.items():
            line = self.definitions[name]
            if name in self.species:
                if value != value.to_integral_value():
                    self.issue(line, name, f"'{name}' counts molecules and must be a whole number.",
                               "Enter a non-negative integer, such as 10.")
                elif value > MAX_COUNT:
                    self.issue(line, name, f"The starting count of '{name}' is too large.",
                               f"Use a count of at most {MAX_COUNT}.")
                else:
                    species[name] = Species(name, int(value), name in self.fixed)
            elif name in self.rates:
                rate = float(value)
                if not math.isfinite(rate) or (value and rate == 0.0):
                    self.issue(line, name, f"The rate '{name}' is outside the supported numerical range.",
                               "Choose a finite rate representable as a double-precision number.")
                else:
                    rates[name] = rate
            else:
                warnings.append(Issue(line, name, f"No reaction uses the assigned name '{name}'.",
                                      "Check the spelling or remove the extra assignment.", self.lines[line - 1]))
        if self.issues:
            raise ModelError(self.issues)

        # Reserve every user name before numbering, including names on later lines.
        occupied = set(self.definitions) | set(self.reaction_names)
        counter = 1
        reactions = []
        for reaction in self.reactions:
            if not reaction.name:
                while f"J{counter}" in occupied:
                    counter += 1
                reaction = replace(reaction, name=f"J{counter}")
                counter += 1
            reactions.append(reaction)
        return Model(tuple(species[name] for name in self.species), tuple(reactions),
                     {name: rates[name] for name in self.rates}, tuple(warnings))


def parse_model(text: str) -> Model:
    """Read assignments and reactions in any order, or raise a line-sorted ModelError."""
    return _Parser(text).build()
