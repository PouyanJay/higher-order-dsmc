"""Where H-DSMC pays, and why: figures/where.pdf.

    uv run python figure_where.py

(a) How many times as fast as the faster way of running Bird's scheme a
whole flow is with H-DSMC, by how many particles there are in a cell, how
many in the gas, and what a collision costs; (b) the same for every flow
whose collisions were timed apart, against the share of the time that
Bird's scheme spends on its collisions. The curves are what a gain in the
collisions alone is worth in the whole flow.
"""

import collections
import csv
import os

import numpy as np
from matplotlib.patches import FancyBboxPatch

import speeds
from style import HAIR, HERE, INK, MEDIUM, QUIET, SIGNED, TWO, badge, headline, method, mixed, plt, said, save

CHEAP, ARGON = "a whole flow, by its size", "argon, a step in parts and rounds that do not wait"
OWN = "argon by its own force, a step in parts"
ROWS = (
    ("A cheap collision", "10 million", ("a whole flow, small",), 10**7),
    ("", "100 million", (CHEAP,), 10**8),
    ("", "1 billion", (CHEAP,), 10**9),
    ("Argon, followed:\nLennard-Jones", "1 million", (ARGON,), 10**6),
    ("", "10 million", (ARGON,), 10**7),
    ("", "100 million", (ARGON,), 10**8),
    ("Argon, followed:\nits own force", "1 million", (OWN,), 10**6),
    ("", "10 million", (OWN,), 10**7),
    ("", "100 million", (OWN,), 10**8),
)
APART = 0.24
CELLS = (50, 500, 5000, 50000, 500000, 5000000)
LIMIT = np.log2(2.8)


def colour_of(ratio):
    return SIGNED(0.5 + 0.5 * np.clip(np.log2(ratio) / LIMIT, -1, 1))


def ratio_of(rows, what, particles, cell, order):
    """Over the faster of the two ways of Bird's scheme, for the same time
    of the gas."""
    here = [r for r in rows if r["what"] in what and int(float(r["particles"])) == particles and int(float(r["per_cell"])) == cell and r["card"] == "H100"]
    ours = [r for r in here if r["method"].startswith("hdsmc-%d" % order) and r["rounds_wait"] != "yes"]
    if not ours:
        return None
    fastest = min(ours, key=lambda r: float(r["seconds_for_a_unit_of_time"]))
    return min(float(fastest[way]) for way in ("over_batches", "over_a_thread_to_a_cell") if fastest[way])


def tiles(axis):
    with open(os.path.join(HERE, "data", "speeds.csv")) as f:
        rows = list(csv.DictReader(f))
    axis.grid(False)
    axis.set_xlim(-0.06, len(CELLS))
    axis.set_ylim(len(ROWS) + 2 * APART, 0)
    for j, (kind, size, what, particles) in enumerate(ROWS):
        top = j + APART * (j // 3)
        for i, cell in enumerate(CELLS):
            found = [ratio_of(rows, what, particles, cell, order) for order in (2, 3)]
            if found[0] is None:
                axis.add_patch(FancyBboxPatch((i + 0.07, top + 0.10), 0.86, 0.80, boxstyle="round,pad=0,rounding_size=0.07", facecolor="none", edgecolor="#e3e6ec", linewidth=0.8))
                continue
            for k, ratio in enumerate(found):
                tint = colour_of(ratio)
                box = FancyBboxPatch((i + 0.07 + 0.44 * k, top + 0.10), 0.42, 0.80, boxstyle="round,pad=0,rounding_size=0.07", facecolor=tint, edgecolor="none")
                axis.add_patch(box)
                light = np.dot(tint[:3], (0.299, 0.587, 0.114))
                axis.text(i + 0.28 + 0.44 * k, top + 0.50, "%.2f" % ratio, ha="center", va="center", fontsize=6.9, fontfamily=MEDIUM, color="white" if light < 0.60 else INK)
        put = dict(xycoords=("axes fraction", "data"), textcoords="offset points", ha="right", va="center", annotation_clip=False)
        axis.annotate(size, (0, top + 0.5), xytext=(-4, 0), fontsize=7.2, color=QUIET, **put)
        if kind:
            axis.annotate(kind, (0, top + 0.5), xytext=(-52, 0), fontsize=7.4, fontfamily=MEDIUM, color=INK, linespacing=1.35, **put)
    for i, order in enumerate((2, 3)):
        badge(axis, 0.28 + 0.44 * i, 0.0, method("hdsmc-%d" % order), size=6.4, across=(0, 4.5))
    axis.set_yticks([])
    axis.set_xticks([i + 0.5 for i in range(len(CELLS))])
    axis.set_xticklabels(["50", "500", "5,000", "50,000", "500,000", "5 million"])
    axis.tick_params(length=0)
    axis.spines["bottom"].set_visible(False)
    axis.set_xlabel("particles in a cell")
    headline(axis, "a", "Where it pays", "Times as fast as the faster of two ways to run Bird's scheme. In each tile: the second order, then the third. Empty: not run", left=-121.0, above=12.0)


def shares():
    groups = collections.defaultdict(list)
    for run in speeds.read():
        if run.get("seconds_per_step") and run.get("seconds_of_the_collisions") and run.get("flow") not in (None, "one cell", "adrift"):
            groups[speeds.the_gas_of(run)].append(run)
    for gas, runs in groups.items():
        kinds = collections.defaultdict(list)
        for run in runs:
            if run.get("waited"):
                continue
            unit = run.get("time_step") or run["zeta"]
            kinds[run["contestant"], run["zeta"]].append((run["seconds_per_step"] / unit, run["seconds_of_the_collisions"] / run["seconds_per_step"]))
        mean = {kind: np.mean(some, axis=0) for kind, some in kinds.items()}
        bird = min((v for k, v in mean.items() if k[0].startswith("bird")), key=lambda v: v[0], default=None)
        if bird is None:
            continue
        for order in (2, 3):
            ours = min((v[0] for k, v in mean.items() if k[0].startswith("hdsmc-%d" % order)), default=None)
            if ours:
                yield gas, order, bird[1], bird[0] / ours


def why(axis):
    s = np.linspace(0, 1, 300)
    axis.set_yscale("log", base=2)
    axis.set_xlim(0.1, 1.015)
    axis.set_ylim(0.66, 3.25)
    for gain in (1.5, 2.0, 3.0):
        y = 1.0 / (1.0 - s + s / gain)
        axis.plot(s, y, color=HAIR, linewidth=1.2, zorder=1)
        at = {1.5: 0.40, 2.0: 0.70, 3.0: 0.66}[gain]
        said(axis, "%g×" % gain, (at, 1.0 / (1.0 - at + at / gain)), QUIET, size=6.8)
    axis.axhline(1.0, color=INK, linewidth=1.0, zorder=1.5)
    said(axis, "as fast as Bird", (0.985, 0.94), QUIET, size=6.8, ha="right")
    found = list(shares())
    for order in (2, 3):
        m = method("hdsmc-%d" % order)
        axis.scatter([f[2] for f in found if f[1] == order], [f[3] for f in found if f[1] == order], s=19, marker=m.marker, color=m.colour, edgecolor="white", linewidth=0.6, zorder=3 + order, alpha=0.95)
    vortex = next(f for f in found if f[0][1] == "R" and f[0][7] < 100 and f[0][5] > 10**8 and f[1] == 2)
    axis.annotate("42 in a cell: slower than Bird", (vortex[2], vortex[3]), xytext=(16, -1), textcoords="offset points", fontsize=7.0, color=QUIET, va="center", linespacing=1.3)
    for i, order in enumerate((2, 3)):
        badge(axis, 0.135, 2.95 - 0.28 * i, method("hdsmc-%d" % order), name="H-DSMC %d" % order, size=6.6, colour=mixed(method("hdsmc-%d" % order).colour, INK, 0.2))
    axis.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
    axis.set_xticklabels(["20%", "40%", "60%", "80%", "100%"])
    axis.set_yticks([0.75, 1, 1.5, 2, 3])
    axis.set_yticklabels(["0.75×", "1×", "1.5×", "2×", "3×"])
    axis.yaxis.set_minor_locator(plt.NullLocator())
    axis.set_xlabel("share of the time that Bird's scheme spends on its collisions")
    print("%d dots in %d flows" % (len(found), len(found) // 2))


def main():
    figure = plt.figure(figsize=(TWO, 1.066 * TWO))
    top = figure.add_axes([0.232, 0.505, 0.755, 0.4006])
    low = figure.add_axes([0.065, 0.056, 0.922, 0.324])
    tiles(top)
    why(low)
    headline(low, "b", "Why: there is only as much to gain as the collisions take", "A dot is a whole flow. The grey curves: the collisions alone made 1.5, 2 and 3 times as fast, and all else left as it is", left=-32.0)
    save(figure, "where")


if __name__ == "__main__":
    main()
