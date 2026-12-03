"""Matplotlib views of completed trajectories, ensembles and validation checks."""

from io import BytesIO
import math

import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure
import numpy as np

# Index this palette with the full model order, even when only one species is shown.
COLORS = ("#006DAA", "#BF511D", "#008266", "#79549A", "#A97600", "#514D8A",
          "#8F4368", "#48682B", "#97503A", "#526575")
TIME = "Time (model time units)"
COUNT = "Molecule count"


def _color(column):
    return COLORS[column % len(COLORS)]


def _axes(ax, xlabel=TIME, ylabel=COUNT):
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#DFE5E8", linewidth=0.7)
    ax.set_axisbelow(True)


def _steps(ax, trajectory, column, t_end, **style):
    # Hold the last observed count through T. The event list and CSV stay intact.
    times = trajectory.times
    counts = trajectory.counts[:, column]
    if times[-1] < t_end:
        times = np.append(times, t_end)
        counts = np.append(counts, counts[-1])
    ax.step(times, counts, where="post", **style)


def single_figure(trajectory, t_end, selected_species):
    fig = Figure(figsize=(8.6, 4.2), layout="constrained")
    ax = fig.subplots()
    for name in selected_species:
        column = trajectory.species.index(name)
        _steps(ax, trajectory, column, t_end, color=_color(column), label=name,
               marker="o" if t_end == 0 else None)
    _axes(ax)
    if selected_species:
        fig.legend(loc="outside right center", frameon=False)
    return fig


def ensemble_figure(result, t_end, selected_species):
    fig = Figure(figsize=(8.6, 4.2), layout="constrained")
    ax = fig.subplots()
    for name in selected_species:
        column = result.species.index(name)
        color = _color(column)
        for path in result.kept_runs:
            _steps(ax, path, column, t_end, color=color, linewidth=0.65, alpha=0.22)
        mean, sd = result.mean[:, column], result.sd[:, column]
        ax.fill_between(result.grid, mean - sd, mean + sd, color=color, alpha=0.18)
        ax.plot(result.grid, mean, color=color, linewidth=2, label=f"{name} mean ± 1 SD")
    _axes(ax)
    if selected_species:
        fig.legend(loc="outside right center", frameon=False)
    return fig


def plot_v1(cases):
    fig = Figure(figsize=(4.6 * len(cases), 3.9), layout="constrained")
    axes = fig.subplots(1, len(cases), squeeze=False, sharey=True)[0]
    for ax, (end, counts, expected) in zip(axes, cases, strict=True):
        counts = np.asarray(counts)
        x = np.arange(counts.min(), counts.max() + 1)
        bins = np.arange(x[0] - 0.5, x[-1] + 1.5)
        ax.hist(counts, bins=bins, weights=np.full(len(counts), 1 / len(counts)),
                color=_color(0), alpha=0.55, label="Simulated A")
        pmf = [math.exp(k * math.log(expected) - expected - math.lgamma(k + 1)) for k in x]
        ax.plot(x, pmf, linewidth=2, color="#25272D", label="Poisson probability")
        ax.set_title(f"T = {end:g}")
        _axes(ax, COUNT, "Probability per count")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=2, frameon=False)
    return fig


def plot_v2(grid, species, mean, sd, ref_mean, ref_sd, z_mean, z_sd):
    fig = Figure(figsize=(9.6, 2.65 * len(species)), layout="constrained")
    axes = fig.subplots(len(species), 2, squeeze=False, sharex=True)
    for col, (name, (count_ax, z_ax)) in enumerate(zip(species, axes, strict=True)):
        color = _color(col)
        for m, s, style, label, hatch in [
            (mean, sd, "-", "Platform", None),
            (ref_mean, ref_sd, "--", "Tellurium", "///"),
        ]:
            count_ax.fill_between(grid, m[:, col] - s[:, col], m[:, col] + s[:, col],
                                  facecolor=color, edgecolor=color, alpha=0.16, hatch=hatch)
            count_ax.plot(grid, m[:, col], linestyle=style, color=color,
                          linewidth=2.6 if style == "-" else 1.4, label=label,
                          gapcolor="white" if style == "--" else None)
        count_ax.set_title(f"{name} · mean ± 1 SD", loc="left")
        z_ax.axhspan(-2, 2, color="#CCDCD3", alpha=0.5)
        z_ax.axhline(0, color="#7A8286", linewidth=0.7)
        z_ax.plot(grid[1:], z_mean[:, col], color=color, label="Mean")
        z_ax.plot(grid[1:], z_sd[:, col], color="#41474C", linestyle="--", label="SD")
        z_ax.set_title(f"{name} · platform minus Tellurium", loc="left")
        xlabel = TIME if col == len(species) - 1 else ""
        _axes(count_ax, xlabel)
        _axes(z_ax, xlabel, "Pointwise diagnostic (z)")
        if col == len(species) - 1:
            count_ax.legend(labels=["Platform · plain band", "Tellurium · hatched band"],
                            handles=count_ax.lines, loc="upper center", bbox_to_anchor=(0.5, -0.32),
                            ncols=2, fontsize=8, frameon=False)
            z_ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncols=2,
                        fontsize=8, frameon=False)
    return fig


def plot_v3(runs, seeds, t_end):
    fig = Figure(figsize=(8.6, 4.2), layout="constrained")
    ax = fig.subplots()
    # A wide solid stroke underneath the pale dashed replay shows their coincidence.
    for run, seed, role, color, style, width in zip(
        runs, seeds, ("first run", "replay", "new seed"),
        (_color(0), "#BDE6F5", "#4B5257"), ("-", "--", ":"), (3.8, 1.8, 1.7),
        strict=True,
    ):
        _steps(ax, run, run.species.index("A"), t_end, color=color, linestyle=style,
               linewidth=width, label=f"{role.capitalize()} · {seed}")
    _axes(ax)
    ax.set_title("A in the Section 2 model", loc="left")
    fig.legend(loc="outside right center", frameon=False)
    return fig


def plot_parser(rows):
    fig = Figure(figsize=(9, 0.54 * len(rows) + 0.85), layout="constrained")
    ax = fig.subplots()
    ax.axis("off")
    cells = [(case, "PASS" if passed else "FAIL", detail) for case, passed, detail in rows]
    table = ax.table(cellText=cells, colLabels=("Model", "Check", "Observed result"),
                     cellLoc="left", colLoc="left", colWidths=[0.32, 0.11, 0.57], bbox=[0, 0, 1, 1])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor("#EAF0F3" if row % 2 == 0 else "#F7F9FA")
        if row == 0:
            cell.set_text_props(weight="bold")
        elif col == 1:
            cell.set_text_props(weight="bold", color="#196747" if rows[row - 1][1] else "#A33F27")
    return fig


def figure_png(figure):
    """Encode the same figure for browser display, download or the validation script."""
    with BytesIO() as output:
        figure.savefig(output, format="png", dpi=150, facecolor="white")
        return output.getvalue()
