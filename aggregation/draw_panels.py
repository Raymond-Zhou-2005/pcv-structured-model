"""Draw manuscript Figs 1, 2 and 4–8 from repository data (Arial required)."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import hashlib
import json
import xml.etree.ElementTree as ET

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullFormatter
from matplotlib.text import Text
import numpy as np
import pandas as pd
from PIL import Image

WIDTH = 7.4
PRODUCTS = ("PCV10-GSK", "PCV13", "PCV10-SII")
COLORS = ("#176080", "#18745E", "#A6472B")
MARKERS = ("o", "s", "D")
STRATEGIES = ("No vaccination", "On time (011)", "Delayed/incomplete (111)")
S_COLORS = ("#5B6067", COLORS[0], COLORS[2])
S_LINES = (":", "-", "--")
STATES = ("Non-programme", "Enrolled, no dose", "One dose", "Two doses", "Booster")
GRID = "#DDE4E8"
INK = "#23313A"
GAINS = "qalys_gained_per100k"
COST = "incremental_costs_per100k"
CASES = "cases_averted_per100k"
DEATHS = "deaths_averted_per100k"
APP = Path("research/inputs/Final/outputs")
DATA = Path("revision/data")
CTMC = Path("revision/outputs")
ORDER = ("000", "100", "010", "001", "110", "101", "011", "111")

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 9.5, "axes.titlesize": 10.5,
    "axes.labelsize": 9.2, "xtick.labelsize": 9.2, "ytick.labelsize": 9.2,
    "legend.fontsize": 9.2, "legend.frameon": False,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#7B8A93",
    "xtick.color": INK, "ytick.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
    "xtick.major.width": .7, "ytick.major.width": .7,
    "svg.fonttype": "none", "svg.hashsalt": "pcv-2026-11-27",
    "pdf.fonttype": 42, "savefig.facecolor": "white",
    "axes.formatter.use_mathtext": False,
})


def panel(ax, letter, title):
    ax.set_gid(f"panel-{letter}")
    ax.set_title(f"{letter}  {title}", loc="left", fontweight="bold", pad=6)
    ax.set_axisbelow(True)


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, lw=.55)


def legend(fig, handles, columns=3):
    fig.legend(handles=handles, loc="outside lower center", ncol=columns,
               columnspacing=1.15, handletextpad=.4)


def keys(labels, colors, markers=None, styles=None):
    if markers is None:
        markers = (None,) * len(labels)
    if styles is None:
        styles = ("none",) * len(labels)
    return [Line2D([], [], color=color, marker=marker, linestyle=style,
                   markersize=5, linewidth=1.5, label=label)
            for label, color, marker, style in zip(labels, colors, markers, styles)]


def label_grid(ax, values):
    ax.set_xscale("log", base=2)
    ax.set_xticks(values, ["1" if x == 1 else f"1/{round(1/x)}" for x in values])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set(xlabel="Step size (months)", xlim=(1.12, min(values)*.89))


def figure6(root):
    ctmc = pd.read_csv(root/DATA/"ctmc.csv")
    errors = pd.read_csv(root/DATA/"manufactured.csv").sort_values("h")
    gains = pd.read_csv(root/DATA/"refinement.csv")
    distrib = pd.read_csv(root/CTMC/"ctmc_absorbing_event.csv").set_index("month").loc[12]
    simulated = pd.read_csv(root/CTMC/"ctmc_absorbing_replicates.csv")
    samples = simulated.loc[simulated.month.eq(12), "absorbing_count"]
    assert (ctmc.exact-ctmc.ode).abs().max() < 1e-10
    assert len(samples) == distrib.replicates
    assert np.isclose(samples.std(ddof=1), distrib.MC_count_SD)
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 5.8), layout="constrained")

    ax = axs[0, 0]
    panel(ax, "A", "Matched state probabilities")
    sc = (COLORS[0], "#C58118", COLORS[1], "#9B598D", "#565D61")
    sm = ("o", "s", "D", "^", "v")
    for state, df in ctmc.groupby("state"):
        ax.plot(df.month, df.exact, color=sc[state], marker=sm[state], ms=4,
                lw=1.3, label=f"State {state}")
        ax.plot(df.month, df.ode, color=INK, marker="+", ms=4, ls="none", zorder=4)
    ax.plot([], [], color=INK, marker="+", ms=5, ls="none", label="ODE")
    ax.set(xlabel="Time (months)", ylabel="State probability", ylim=(-.035, 1.04))
    ax.legend(ncol=2, loc="upper right", columnspacing=.7, handletextpad=.4)
    grid(ax)

    ax = axs[0, 1]
    panel(ax, "B", "Manufactured transport")
    ax.loglog(errors.h, errors.L1_density_error, "o-", color=COLORS[0], ms=4,
              lw=1.35, label="Cell-mass L1 error")
    ax.loglog(errors.h, errors.total_error, "s--", color=COLORS[2], ms=4,
              lw=1.35, label="Total-population error")
    label_grid(ax, sorted(errors.h, reverse=True))
    ax.set_yticks([1, 10, 100], ["1", "10", "100"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel("Absolute error (children)")
    ax.legend(loc="upper right")
    grid(ax)

    ax = axs[1, 0]
    panel(ax, "C", "Programme grid refinement")
    for vaccine, color, marker in zip(PRODUCTS, COLORS, MARKERS):
        rows = gains[gains.vaccine.eq(vaccine)].sort_values("h")
        assert len(rows) == 5
        ref = rows[GAINS].iloc[0]
        rel = abs(rows[GAINS]/ref-1)
        assert np.allclose(rel, rows[f"{GAINS}_relative_error_to_k16"], atol=1e-13)
        ax.plot(rows.h, 100*rel, color=color, marker=marker, lw=1.3, ms=4,
                label=vaccine)
    label_grid(ax, [1, 1/2, 1/4, 1/8, 1/16])
    ax.set_ylabel("Absolute deviation from 1/16 grid (%)")
    ax.legend(loc="upper right", handletextpad=.4, handlelength=1.4)
    grid(ax)

    ax = axs[1, 1]
    panel(ax, "D", "Terminal counts at month 12")
    bins = np.arange(14240, 15001, 25)
    assert samples.between(bins[0], bins[-1]).all()
    ax.hist(samples, bins=bins, histtype="stepfilled", color="#A8CBDC",
            edgecolor=COLORS[0], linewidth=.7, label="1,000 simulated counts")
    ax.axvline(distrib.expected_absorbing_count, ymax=.78, color=INK, lw=1.25, label="Exact mean")
    for i, bound in enumerate((distrib.count_prediction_2p5_percent,
                               distrib.count_prediction_97p5_percent)):
        ax.axvline(bound, ymax=.78, color=COLORS[2], ls="--", lw=1.15,
                   label="Central 95% binomial limits" if i == 0 else None)
    ax.set(xlabel="Absorbed individuals", ylabel="Replicates", ylim=(0, 130))
    ax.legend(loc="upper right", handlelength=1.1, handletextpad=.3,
              labelspacing=.3, borderaxespad=.3)
    grid(ax)
    return fig


def representation(ax):
    """Relate the matched forward equations to an age-resolved programme."""
    panel(ax, "A", "From individual transitions to an open population")
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    blue, green, muted = COLORS[0], COLORS[1], "#7B8992"

    def line(x0, y0, x1, y1, color, style="-", width=1.1):
        ax.plot([x0, x1], [y0, y1], color=color, ls=style, lw=width)

    def arrow(x0, y0, x1, y1, color, width=1.1):
        ax.annotate("", (x1, y1), (x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=width,
                                    shrinkA=0, shrinkB=0, mutation_scale=8))

    def label(x, y, word, **kwargs):
        ax.text(x, y, word, va="center", **kwargs)

    label(.007, .93, "Fixed-rate Markov chain", weight="bold", color=blue)
    for x, state in ((.059, "i"), (.171, "j"), (.283, "k")):
        ax.scatter(x, .739, s=188, facecolor="#ECF3F7", edgecolor=blue, lw=1)
        label(x, .739, state, ha="center", weight="bold", color=blue)
    arrow(.076, .739, .154, .739, blue)
    arrow(.188, .739, .266, .739, blue)
    label(.007, .573, "Forward ODE", weight="bold")
    label(.007, .468, "State probabilities  p(t)")
    label(.007, .367, "Expected counts  N p(t)")
    label(.007, .205, "Independent individuals", weight="bold")
    label(.007, .105, "Multinomial counts at time t")

    line(.383, .07, .383, .94, GRID, width=1.0)
    label(.412, .93, "Age–calendar PDE", weight="bold", color=green)
    x0, y0, x1, y1 = .458, .33, .94, .82
    arrow(x0, y0, x1+.025, y0, INK)
    arrow(x0, y0, x0, y1+.028, INK)
    label(x0-.034, .65, "Age", rotation=90, ha="center")
    for level in (.482, .605):
        line(x0, level, x1, level, muted, style=(0, (3, 2)), width=.65)
    label(x1, .652, "Dose ages", ha="right", fontsize=9.2,
          bbox=dict(facecolor="white", edgecolor="none", pad=.35), zorder=5)
    # All characteristic segments have the same age/calendar slope.
    for xb, yb, length, key in ((x0, .53, .172, False),
                                (x0, .385, .24, False),
                                (.525, y0, .278, True),
                                (.642, y0, .249, False),
                                (.76, y0, .173, False)):
        color = green if key else "#A6B4BB"
        arrow(xb, yb, xb+length, yb+1.66*length, color, 1.9 if key else .85)
        if yb == y0:
            ax.scatter(xb, yb, s=13, color=green, zorder=4)
        if key:
            for level in (.482, .605):
                ax.scatter(xb+(level-yb)/1.66, level, s=18, color=green,
                           edgecolor="white", linewidth=.65, zorder=4)
    label(.555, .265, "Births", ha="center", color=green)
    label(.962, .265, "Calendar time", ha="right")
    ax.annotate("One cohort ODE", xy=(.775,.745), xytext=(.609,.814),
                ha="center", va="center", color=green, fontsize=9.2,
                arrowprops=dict(arrowstyle="-", color=green, lw=.65, shrinkB=2))
    ax.add_patch(Rectangle((.402, .035), .586, .130, facecolor="#E9F2EF", edgecolor="none"))
    label(.695, .100, "Population A → C → r → H → event rates",
          ha="center", weight="bold", color="#185443", fontsize=9.2)


def figure2(root):
    names = ("no_vaccination", "pcv13_D0W1G1", "pcv13_D1W1G1")
    scenarios = []
    for name in names:
        run = root/APP/"runs"/name
        with np.load(run/"states.npz") as archive:
            mass = archive["alive_after_births_and_doses"]
        herd = pd.read_csv(run/"herd.csv")
        monthly = pd.read_csv(run/"monthly.csv")
        assert mass.shape == (120, 5, 60) and len(herd) == len(monthly) == len(mass)
        scenarios.append((mass, herd, monthly))
    assert not scenarios[0][0][:, 3:].any()

    fig = plt.figure(figsize=(WIDTH, 8.60), layout="constrained")
    outer = fig.add_gridspec(5, 1, height_ratios=[2.15, 1.36, .19, 1.35, 1.45])
    maps = outer[0].subgridspec(1, 2)
    map_a, map_b = (fig.add_subplot(maps[i]) for i in range(2))
    counts_on = scenarios[1][0][:, 3:].sum(1).T / 1e3
    counts_delayed = scenarios[2][0][:, 3:].sum(1).T / 1e3
    difference = counts_on-counts_delayed
    assert np.all(difference >= -1e-9) and np.isclose(difference.max(), 46.9675145972)
    for ax, letter, title, values, cmap, color_ticks, color_label in (
        (map_a, "A", "At least two doses: on time (011)", counts_on, "Blues",
         [0, 50, 100], "Thousands per one-month age bin"),
        (map_b, "B", "At least two doses: 011 − 111", difference, "Oranges",
         [0, 20, 40], "Difference (thousands per age bin)"),
    ):
        panel(ax, letter, title)
        img = ax.pcolormesh(np.arange(121)/12, np.arange(61), values, cmap=cmap,
                            vmin=0, vmax=values.max(), shading="flat", edgecolors="face",
                            linewidth=.10, antialiased=False, rasterized=False)
        img.set_gid(f"heatmap-{letter}-cells")
        ax.set(ylabel="Age (months)" if letter == "A" else "", yticks=[0, 20, 40, 60],
               xlim=(0, 10), xticks=[0, 2, 4, 6, 8, 10])
        if letter == "B":
            ax.tick_params(axis="y", labelleft=False)
        cb = fig.colorbar(img, ax=ax, location="bottom", shrink=.86, pad=.06, aspect=35,
                          ticks=color_ticks)
        cb.ax.set_gid(f"colorbar-{letter}")
        cb.set_label(color_label, labelpad=1)
        cb.solids.set_rasterized(False)

    state_grid = outer[1].subgridspec(1, 3)
    months = np.arange(120)/12
    state_colors = ("#6C747B", "#86577A", "#A76414", COLORS[1], COLORS[0])
    state_styles = (":", (0, (5, 1, 1, 1)), "-.", "--", "-")
    state_names = ("Outside programme", "Enrolled, no dose", "One dose", "Two doses", "Booster")
    for i, (mass, _, _) in enumerate(scenarios):
        ax = fig.add_subplot(state_grid[i])
        if i == 0:
            panel(ax, "C", STRATEGIES[i])
            ax.set_ylabel("Children (millions)")
        else:
            ax.set_gid(("panel-C-011", "panel-C-111")[i-1])
            ax.set_title(STRATEGIES[i], loc="left", weight="bold", pad=6)
            ax.tick_params(axis="y", labelleft=False)
        for g, (color, style) in enumerate(zip(state_colors, state_styles)):
            line, = ax.plot(months, mass[:, g, :].sum(1)/1e6, color=color, ls=style, lw=1.4)
            line.set_gid(f"programme-state-{i}-{g}")
        ax.set(xlim=(0, 10), ylim=(-.2, 7.25), xticks=[0, 2, 4, 6, 8, 10], yticks=[0, 2, 4, 6])
        grid(ax)

    legend_ax = fig.add_subplot(outer[2])
    legend_ax.set_gid("programme-state-legend")
    legend_ax.set_axis_off()
    legend_ax.legend(handles=keys(state_names, state_colors, styles=state_styles),
                     loc="center", ncol=5, handlelength=1.7, handletextpad=.35,
                     columnspacing=.8)

    metrics = outer[3].subgridspec(1, 3)
    lower = outer[4].subgridspec(1, 2)
    ax = {key: fig.add_subplot(metrics[i]) for i, key in enumerate("DEF")}
    ax.update({key: fig.add_subplot(lower[i]) for i, key in enumerate("GH")})
    nv_total = scenarios[0][0].sum((1, 2))
    for (mass, herd, monthly), color, style in zip(scenarios, S_COLORS, S_LINES):
        kw = {"color": color, "linestyle": style, "lw": 1.5}
        ax["D"].plot(months, (mass.sum((1, 2))-nv_total)/1e3, **kw)
        ax["E"].plot(months, herd.carriage_index, **kw)
        build = herd.relative_carriage_index.to_numpy()
        ax["F"].plot(months, build, **kw)
        reached = np.flatnonzero(build >= .9)
        if len(reached):
            first = reached[0]
            ax["F"].scatter(months[first], build[first], color=color, s=15, zorder=4)
        ax["G"].step(months, herd.H_ipd, where="post", **kw)
        annual = monthly.groupby("Year").Monthly_Total_Cases.sum()/1e3
        ax["H"].plot(annual.index, annual, marker="o", ms=3.1, **kw)

    for letter, title, ylabel in (
        ("D", "Survivors vs no vaccination", "Difference (thousands)"),
        ("E", "Weighted dose index", "C"),
        ("F", "Build-up index", "r"),
        ("G", "IPD multiplier", "H"),
        ("H", "Annual disease episodes", "Episodes (thousands)"),
    ):
        item = ax[letter]
        panel(item, letter, title)
        item.set(ylabel=ylabel, xlim=(0, 10), xticks=[0, 2, 4, 6, 8, 10])
        grid(item)
    ax["D"].set(ylim=(-.15, 4.1), yticks=[0, 1, 2, 3, 4])
    ax["E"].set(ylim=(-.01, .42), yticks=[0, .1, .2, .3, .4])
    ax["F"].set(ylim=(-.025, 1.07), yticks=[0, .5, .9])
    ax["F"].axhline(.9, color="#7B8A93", lw=.7, ls=":")
    ax["G"].set(ylim=(.35, 1.04), xlabel="Programme year")
    ax["H"].set(xlim=(.75, 10.25), xticks=[1, 2, 4, 6, 8, 10],
                xlabel="Programme year")
    legend(fig, keys(STRATEGIES, S_COLORS, styles=S_LINES))
    return fig


def figure3(root):
    factorial = pd.read_csv(root/APP/"factorial.csv")
    on = factorial.loc[~factorial.herd_off & factorial.vaccine.isin(PRODUCTS)].copy()
    on["configuration"] = on[["D", "W", "G"]].astype(str).agg("".join, axis=1)
    shap = pd.read_csv(root/APP/"shapley.csv").query("metric == @GAINS")
    herd = pd.read_csv(root/APP/"herd_contributions.csv").query("D == 1 and W == 1 and G == 1")
    interactions = pd.read_csv(root/APP/"interactions.csv")
    dg = interactions.loc[(interactions.vaccine == "PCV13") &
                          (interactions.metric == GAINS) & (interactions.term == "DG"),
                          "interaction_delta"].item()
    assert round(dg, 2) == -26.36
    fig, axs = plt.subplots(3, 2, figsize=(WIDTH, 7.88), layout="constrained",
                            height_ratios=[1, 1, 1.17])
    for ax, metric, letter, title in zip(axs.flat, (CASES, DEATHS, GAINS, COST), "ABCD",
            ("Cases averted", "Deaths averted", "QALYs gained", "Incremental cost")):
        panel(ax, letter, title)
        for i, (vaccine, color, marker) in enumerate(zip(PRODUCTS, COLORS, MARKERS)):
            values = on[on.vaccine.eq(vaccine)].set_index("configuration")[metric]
            full = values.loc[list(ORDER)]
            delta = 100*(full-values.loc["000"])/abs(values.loc["000"])
            ax.scatter(np.arange(8)+.18*(i-1), delta, marker=marker, color=color, s=20)
        ax.axhline(0, color="#68767E", lw=.7, zorder=1)
        ax.set(xticks=range(8), xticklabels=ORDER, xlim=(-.47, 7.47),
               ylabel="Change from 000 (%)")
        if letter in "CD":
            ax.set_xlabel("Factorial configuration (D W G)")
        grid(ax)
    ax = axs[2, 0]
    panel(ax, "E", "Shapley allocation (000 − 111)")
    left = np.zeros(3)
    for factor, label, color, hatch in zip(
            "DWG", ("D  Dosing", "W  Waning", "G  Herd build-up"),
            ("#658BAE", "#A982B8", "#E6B860"), ("", "//", "..")):
        values = -shap[shap.factor.eq(factor)].set_index("vaccine").loc[list(PRODUCTS), "shapley_delta"]
        assert min(values) >= 0
        ax.barh(range(3), values, left=left, color=color, edgecolor="white",
                linewidth=.65, hatch=hatch, label=label, height=.57)
        left += values.to_numpy()
    for i, total in enumerate(left):
        v = PRODUCTS[i]
        row = on[on.vaccine.eq(v)].set_index("configuration")[GAINS]
        assert np.isclose(total, row.loc["000"]-row.loc["111"])
        g = shap[shap.factor.eq("G") & shap.vaccine.eq(v)].iloc[0]
        ax.text(total+6, i, f"{g.share_of_joint_pct:.1f}%", va="center")
    ax.set(xlim=(0, 427), ylim=(2.55, -.65), yticks=range(3),
           yticklabels=PRODUCTS, xlabel="QALY reduction per 100,000 births")
    ax.legend(loc="upper center", ncol=3, bbox_to_anchor=(.47, -.36),
              handlelength=1, handletextpad=.4, columnspacing=.6)
    grid(ax, "x")
    ax = axs[2, 1]
    panel(ax, "F", "Paired herd contrast (111)")
    paired = herd.set_index("vaccine").loc[list(PRODUCTS)]
    off, indirect = (paired[f"{k}_{GAINS}"].to_numpy() for k in ("direct_only", "indirect"))
    assert np.allclose(off+indirect, paired[f"total_{GAINS}"])
    ax.barh(range(3), off, color="#A7B0B8", label="Herd off (H = 1)", height=.57)
    ax.barh(range(3), indirect, left=off, color=COLORS[1], label="Indirect gain", height=.57)
    for i, (p, q) in enumerate(zip(off, indirect)):
        ax.text(p+q/2, i, f"{100*q/(p+q):.1f}%", ha="center", va="center",
                color="white", fontweight="bold")
    ax.set(xlim=(0, 1720), xticks=[0, 400, 800, 1200, 1600], ylim=(2.55, -.65), yticks=range(3),
           yticklabels=PRODUCTS, xlabel="QALYs gained per 100,000 births")
    ax.legend(loc="upper center", ncol=2, bbox_to_anchor=(.49, -.36),
              handlelength=1, handletextpad=.4, columnspacing=.8)
    grid(ax, "x")
    legend(fig, keys(PRODUCTS, COLORS, MARKERS))
    return fig


def figure4(root):
    s = pd.read_csv(root/APP/"schedules.csv")
    order = ("2-4-12", "3-5-12", "2-5-12", "3-6-12", "2-4-15", "3-5-15",
             "delayed", "completion_catchup", "dose1_only")
    labels = [value.replace("-", " / ") for value in order[:6]]
    labels += ["Delayed/incomplete", "Completion recovery", "One dose only"]
    assert len(s) == 27 and set(s.strategy) == set(order)
    fig, axs = plt.subplots(2, 3, figsize=(WIDTH, 7.82), layout="constrained",
                            gridspec_kw={"width_ratios": [1, 1, 1]})
    title = ("QALYs gained", "Cases averted", "Incremental cost")
    yrange = np.r_[np.arange(6), np.arange(6, 9)+.37]
    for row, (axes, letters) in enumerate(zip(axs, ("ABC", "DEF"))):
        change = row == 0
        n = len(order)-1 if change else len(order)
        y = yrange[:n]
        scale_values = (1, 1, 1e3) if change else (1, 1e3, 1e6)
        units = ("QALYs", "Episodes", "Thousand scenario USD") if change else (
            "QALYs", "Thousand episodes", "Million scenario USD")
        for i, (ax, letter, metric, name, scale, unit) in enumerate(
            zip(axes, letters, (GAINS, CASES, COST), title, scale_values, units)
        ):
            panel(ax, letter, "Δ " + (name if name.startswith("QALY") else name[0].lower()+name[1:]) if change else name)
            ax.axhspan(5.63, y[-1]+.53, facecolor="#F0F4F6", zorder=0)
            if change:
                ax.axvline(0, color="#68767E", lw=.85, zorder=1)
            for k, (vaccine, color, marker) in enumerate(zip(PRODUCTS, COLORS, MARKERS)):
                values = s[s.vaccine.eq(vaccine)].set_index("strategy").loc[list(order), metric]
                points = (values-values.iloc[0]).iloc[:n] if change else values
                ax.scatter(points/scale, y+.18*(k-1), color=color, marker=marker, s=23)
            ax.set(yticks=y, ylim=(y[-1]+.55, -.55), xlabel=unit+"\nper 100,000 births")
            if i:
                ax.tick_params(axis="y", left=False, labelleft=False)
            else:
                ax.set_yticklabels(labels[:n])
            grid(ax, "x")
    legend(fig, keys(PRODUCTS, COLORS, MARKERS))
    return fig


def figure5(root):
    s = pd.read_csv(root/DATA/"sensitivity.csv")
    f = pd.read_csv(root/APP/"factorial.csv")
    aom = pd.read_csv(root/DATA/"aom.csv")
    mort = pd.read_csv(root/DATA/"mortality_brackets.csv")
    names = {"price": "Price", "direct_VE": "Direct effectiveness", "CFR": "Case fatality",
             "sequela_cost": "Sequela cost", "utility_loss": "Utility loss",
             "burden": "Disease burden", "waning": "Waning severity", "herd_strength": "Herd strength",
             "delay_probability": "Dose receipt", "birth_seasonality": "Uniform births",
             "healthcare_perspective": "Healthcare perspective"}
    settings = list(dict.fromkeys(zip(s.parameter, s.value)))
    assert len(settings) == 20 and len(s) == 60
    label = [names[p]+(f" ×{v:g}" if p not in ("birth_seasonality", "healthcare_perspective")
                      else "") for p,v in settings]
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 8.03), layout="constrained",
                            height_ratios=[3, 1.14])
    for ax, letter, metric, title in zip(axs[0], "AB", (GAINS, COST),
                                        ("QALY gains", "Incremental cost")):
        panel(ax, letter, title)
        for i, (vaccine, color, marker) in enumerate(zip(PRODUCTS, COLORS, MARKERS)):
            base = f.loc[(~f.herd_off) & f.vaccine.eq(vaccine) &
                         f[["D", "W", "G"]].eq(1).all(axis=1), metric].item()
            rows = s[s.vaccine.eq(vaccine)].set_index(["parameter", "value"]).loc[settings]
            delta = rows[metric]-base
            assert np.allclose(delta, rows["delta_"+metric], rtol=0, atol=1e-7)
            ax.scatter(100*delta/abs(base), np.arange(20)+.30*(i-1), color=color,
                       marker=marker, s=15, zorder=3)
        ax.axvline(0, color="#68767E", lw=.8)
        ax.axhspan(18.55, 19.5, color="#E9F0F3", zorder=0)
        if letter == "B":
            ax.axvline(100, color="#8B9DAA", lw=.75, ls=":", zorder=1)
        ax.set(ylim=(19.55, -.55), yticks=range(20), yticklabels=label,
               xlabel="Change from 111 (%)")
        grid(ax)
    axs[0, 1].tick_params(axis="y", left=False, labelleft=False)

    ax = axs[1, 0]
    panel(ax, "C", "PCV13 otitis media attribution")
    rows = aom[aom.vaccine.eq("PCV13")].sort_values("aom_fraction")
    baseline = rows.loc[rows.aom_fraction.eq(.303), COST].item()/1e6
    ax.axvline(baseline, color="#82929A", lw=.7, ls="--")
    ax.scatter(rows[COST]/1e6, range(len(rows)), color=COLORS[1], s=25)
    ax.set(yticks=range(len(rows)), yticklabels=[f"{f:g}" for f in rows.aom_fraction],
           ylim=(4.55, -.55), ylabel="Attribution fraction",
           xlabel="Million USD per 100,000 births")
    ax.set_xlim(rows[COST].min()/1e6-.25, rows[COST].max()/1e6+.25)
    grid(ax)

    ax = axs[1, 1]
    panel(ax, "D", "PCV13 mortality accounting")
    rows = mort[mort.vaccine.eq("PCV13")].set_index("background").loc[
        ["cause_deleted", "historical_inherited", "historical_neonatal_conditioned",
         "zero_background"]]
    baseline = rows.loc["cause_deleted", GAINS]
    ax.axvline(baseline, color="#82929A", lw=.7, ls="--")
    ax.scatter(rows[GAINS], range(len(rows)), color=COLORS[1], s=25)
    ax.set(yticks=range(len(rows)), yticklabels=("Cause-deleted", "Inherited",
                                              "Neonatal-conditioned", "Zero background"),
           ylim=(3.55, -.55), xlim=(rows[GAINS].min()-1, rows[GAINS].max()+1),
           xlabel="QALYs gained per 100,000 births")
    grid(ax)
    legend(fig, keys(PRODUCTS, COLORS, MARKERS))
    return fig


def diagram_canvas(height, identifier):
    from matplotlib.path import Path as VectorPath
    from matplotlib.patches import PathPatch
    fig = plt.figure(figsize=(WIDTH, height))
    ax = fig.add_axes([.018, .018, .964, .964])
    ax.set(xlim=(0, 100), ylim=(0, 100))
    ax.axis("off")
    ax.set_gid("panel-" + identifier)
    def label(x, y, text, bold=False, color=INK, size=9.3, **kwargs):
        ax.text(x,y,text,va="center",weight="bold" if bold else "normal",
                color=color,fontsize=size,**kwargs)
    def brace(x, top, bottom, color="#71888F"):
        mid=(top+bottom)/2
        # Two cubic shoulders meet at a left-facing cusp.
        pts=[(x+2,top),(x+.2,top),(x+1.3,mid+.6),(x,mid),
             (x+1.3,mid-.6),(x+.2,bottom),(x+2,bottom)]
        ax.add_patch(PathPatch(VectorPath(pts,[1,4,4,4,4,4,4]),
                              fill=False,color=color,lw=1.05))
    def line(x,y,u,v,color="#84979C",lw=.9,**kw):
        ax.plot([x,u],[y,v],color=color,lw=lw,**kw)
    return fig,ax,label,brace,line


def cohort_diagram(root):
    fig,ax,lab,brace,line=diagram_canvas(6.9,"clinical-tree")
    teal="#126B63"; blue="#175777"; rust="#984429"
    lab(1,97,"Birth cohort",True,blue,11)
    line(14,96,18,96,blue)
    brace(18,99,93,blue)
    lab(21,99,"No vaccination")
    lab(21,93,"One product: PCV10-GSK, PCV13 or PCV10-SII")
    lab(1,86,"Both arms follow the same monthly clinical pathways.",True,blue,10.2)
    line(1,82.5,99,82.5)
    lab(1,78,"Month entry",True,blue)
    lab(21,78,"Clinical event",True,blue)
    lab(44,78,"Care / outcome",True,blue)
    lab(74,78,"Persistent outcome",True,blue)
    lab(1,41,"Living child",True)
    line(1,38.6,17,38.6)
    # All disease channels are eligible after the background-survival check.
    brace(17,73,4)
    for y,t in [(73,"Background death"),(60,"Meningitis"),(39,"Pneumonia"),
                (24,"Sepsis"),(14,"Otitis media"),(4,"No acute event")]:
        lab(20,y,t,True,rust if y==73 else INK)
    line(39,73,43,73)
    for yy in (24,14,4):
        line(35,yy,43,yy)
    lab(44,73,"Absorbing",color=rust)
    line(30,60,40,60)
    brace(40,64,56)
    lab(44,64,"Hospital: death",color=rust)
    lab(44,56,"Hospital: survives",color=teal)
    line(59,56,70,56,teal)
    brace(70,67,45,teal)
    for y,t in [(67,"No new sequela"),(62,"Cognitive impairment"),(57,"Epilepsy"),
                (52,"Hemiplegia"),(47,"Hearing loss")]:
        lab(73,y,t,color=teal)
    lab(75,41.7,"→ Implant and/or",color=teal)
    lab(78,38.4,"special education",color=teal)
    line(31,39,40,39)
    brace(40,43,35)
    lab(44,43,"Severe: inpatient")
    lab(44,35,"Non-severe: outpatient")
    lab(44,39.2,"→ Survival or death",color=rust)
    lab(44,31.4,"→ Survival",color=teal)
    lab(44,24,"Hospital: survival or death")
    lab(44,14,"Outpatient: survival")
    lab(44,4,"Survival to next month")
    return fig


def representation_diagram(root):
    fig,ax,lab,brace,line=diagram_canvas(4.7,"representations")
    blue="#175777"; teal="#126B63"; rust="#984429"
    lab(1,97,"A   Continuous-time Markov chain",True,blue,10.8)
    lab(51,97,"B   Forward ODE for one cohort",True,blue,10.8)
    lab(1,84,"State i   →   State j",True)
    lab(51,84,"Forward ODE:  p′ = p Q",True)
    lab(1,73,"Generator Q sets transition rates.")
    lab(51,73,"Expected state counts:  N p.")
    lab(1,63,"Independent paths give a distribution")
    lab(1,57,"of terminal counts at fixed inputs.")
    lab(51,63,"Matched rates and initial probabilities")
    lab(51,57,"give the same state probabilities.")
    line(1,51,99,51)
    lab(1,46,"C   Age–calendar PDE for successive cohorts",True,teal,10.8)
    x0,y0=9,10
    line(x0,y0,53,y0);line(x0,y0,x0,40)
    lab(2,27,"Age",True,rotation=90)
    lab(27,4,"Calendar time",ha="center")
    for xb in [12,20,28,36]:
        xe=min(52,xb+25)
        line(xb,y0,xe,y0+(xe-xb)*1.1,teal if xb==20 else "#A4B4B9",2 if xb==20 else 1)
        ax.scatter(xb,y0,color=teal,s=13,zorder=4)
    line(38,y0,38,39,rust,1.2,ls="--")
    lab(56,38,"One diagonal = one cohort ODE.",True,teal)
    lab(56,28,"Births enter at age zero; dose maps")
    lab(56,22,"apply as each cohort crosses dose ages.")
    lab(56,13,"One time slice pools living dose states",color=rust)
    lab(56,7,"across ages to update shared protection.",color=rust)
    return fig


def export(fig, stem, output):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    w, h = fig.canvas.get_width_height()
    strings = []
    hidden_ticks = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not lo-1e-9 <= tick.get_loc() <= hi+1e-9:
                    hidden_ticks.update((tick.label1, tick.label2))
    for item in fig.findobj(Text):
        if item in hidden_ticks or not item.get_visible() or not item.get_text().strip():
            continue
        box = item.get_window_extent(renderer)
        if box.x1 <= 0 or box.y1 <= 0 or box.x0 >= w or box.y0 >= h:
            continue  # Out-of-range ticks are not drawn.
        assert box.x0 >= -1 and box.y0 >= -1 and box.x1 <= w+1 and box.y1 <= h+1, item.get_text()
        strings.append(item.get_fontsize())
    assert min(strings) >= 9.2 and max(strings) <= 12, (stem, min(strings), max(strings))
    fig.savefig(output/"SVG"/f"{stem}.svg", metadata={"Date": None})
    fig.savefig(output/"PDF"/f"{stem}.pdf", metadata={"CreationDate": None})
    tif = output/"TIFF"/f"{stem}.tif"
    fig.savefig(tif, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    with Image.open(tif) as image:
        rgb = image.convert("RGB")
    rgb.save(tif, compression="tiff_lzw", dpi=(600, 600))
    with Image.open(tif) as image:
        assert image.mode == "RGB" and image.tag_v2[259] == 5
        px = image.size
        dpi = image.info["dpi"]
        assert dpi == (600, 600) and tif.stat().st_size < 10_000_000
        assert 2.63 <= px[0]/dpi[0] <= 7.5 and px[1]/dpi[1] <= 8.75
    svg = ET.parse(output/"SVG"/f"{stem}.svg")
    ns = "{http://www.w3.org/2000/svg}"
    count = Counter(x.tag for x in svg.iter())
    panel_ids = [element.get("id") for element in svg.iter()
                 if element.get("id", "").startswith("panel-")]
    assert count[ns+"text"] > 10 and not count[ns+"image"]
    assert len(panel_ids) == len(set(panel_ids)) and panel_ids
    plt.close(fig)
    return {"figure": stem, "pixels": list(px), "dpi": int(dpi[0]),
            "tiff_bytes": tif.stat().st_size, "editable_text_objects": count[ns+"text"],
            "embedded_raster_objects_in_svg": count[ns+"image"],
            "font_pt": [min(strings), max(strings)],
            "panel_ids": panel_ids}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent/"build"/"figures")
    parser.add_argument("--only", type=int, choices=(1,2,4,5,6,7,8))
    args = parser.parse_args()
    findfont("Arial", fallback_to_default=False)
    for directory in ("SVG", "PDF", "TIFF"):
        (args.output/directory).mkdir(parents=True, exist_ok=True)
    for i, fn in enumerate((cohort_diagram, representation_diagram, figure2, figure3, figure4, figure5, figure6), 1):
        if i >= 3:
            i += 1
        if args.only and i != args.only:
            continue
        record = export(fn(args.inputs), f"Fig{i}", args.output)
        print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
