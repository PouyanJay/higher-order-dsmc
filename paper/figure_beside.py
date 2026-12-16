"""H-DSMC beside the same orders made of Nanbu's steps: figures/beside.pdf.

    uv run python figure_beside.py

(a) The pairs of each round of both, at one step; (b) and (c) how far the
stress and the fourth moment of the speed are off after two mean collision
times, for steps of several lengths, with the curves that the theory
gives (moments.py); (d) the speed in one cell against the size of the
gas; (e) the thickness of shock waves and (f) the time they take. A
billion particles in (b) and (c), eight gases each; twenty million in (e)
and (f).
"""

import collections
import json
import math
import os

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import moments
import shock_data
import stored
import style
from style import FIELD, HAIR, INK, MEDIUM, QUIET, ROOT, TWO, badge, glow, headline, method, mixed, plt, save

TIME = 2.0
FOUR = ("hdsmc-2", "stages-2", "hdsmc-3", "stages-3")
LONGEST = {"hdsmc-2": 2.0 / 3.0, "hdsmc-3": 0.5, "stages-2": 1.0, "stages-3": 1.0}
WAVES = (
    ("Model gas, Mach 8", "vhs-argon", 8.0, 1.6), ("Model gas, Mach 3.38", "vhs-argon", 3.38, 1.6),
    ("Argon, Mach 8", "followed", 8.0, 3.2), ("Argon, Mach 3.8", "followed", 3.8, 3.2),
)


LABELS = {
    "stress": (("hdsmc-2", 0.085, 0.045), ("stages-2", 0.085, 0.0205), ("hdsmc-3", 0.36, 4.0e-5), ("stages-3", 0.36, 1.8e-5)),
    "fourth": (("hdsmc-2", 0.085, 0.048), ("stages-2", 0.085, 0.0235), ("hdsmc-3", 0.36, 7.0e-5), ("stages-3", 0.36, 3.4e-5)),
}


def runs_of(block):
    with open(os.path.join(ROOT, "results", "gpu", "beside-H100-%s.json" % block)) as f:
        return json.load(f)["runs"]


def rounds(axis):
    axis.grid(False)
    rows = (("stages-3", 0.0), ("hdsmc-3", 1.0), ("stages-2", 2.35), ("hdsmc-2", 3.35))
    for name, y in rows:
        left = 0.0
        for k, kinds in enumerate(moments.kinds_of(name, 0.5)):
            wide = 100.0 * 2.0 * sum(p for _, _, p in kinds)
            axis.barh(y, wide - 0.35, left=left, height=0.66, color=FIELD((0.30, 0.50, 0.72)[k]), linewidth=0, zorder=3)
            if wide > 5:
                axis.text(left + 0.5 * wide, y, "%d" % (k + 1), ha="center", va="center", fontsize=7.0, fontfamily=MEDIUM, color=INK if k == 0 else "white", zorder=4)
            left += wide
        badge(axis, -3.0, y, method(name), size=6.6)
    axis.set_xlim(-5.2, 51)
    axis.set_ylim(-0.6, 4.0)
    axis.set_yticks([])
    axis.set_xticks([0, 25, 50])
    axis.set_xticklabels(["0", "25%", "50%"])
    axis.set_xlabel("particles that collide in each round, at a step of 0.5", fontsize=7.0)
    headline(axis, "a", "The same work, otherwise shared", "Filled: H-DSMC. Open: Runge-Kutta", left=-4.0)


def errors(axis, which, letter, title, under):
    of = collections.defaultdict(list)
    for run in runs_of("K"):
        of[run["contestant"], run["steps"]].append(run)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlim(0.075, 1.28)
    low = 1e-5 if which == "stress" else 2e-5
    axis.set_ylim(low, 9e-2)
    for name in FOUR:
        m = method(name)
        steps = np.exp(np.linspace(math.log(0.076), math.log(LONGEST[name]), 60))
        start = of[name, 4 if name.endswith("3") else 6][0]["measured"][-1]["at_the_start"]
        fourth, square = start[2] - 5.0 / 3.0 * start[0] ** 2, 2.0 / 3.0 * start[1] ** 2
        drawn = []
        for z in steps:
            # Between whole numbers of steps, what each step leaves is
            # taken to the power of how many there are.
            n = TIME / z
            below, over = int(math.floor(n)), int(math.floor(n)) + 1
            found = []
            for k in (below, over):
                s, d = moments.left(name, TIME / k, k, fourth, square) if TIME / k <= LONGEST[name] + 1e-9 else (np.nan, np.nan)
                found.append(abs(s - math.exp(-0.5 * TIME)) if which == "stress" else abs(d - moments.exact(TIME, fourth, square)))
            if np.isnan(found[0]):
                found[0] = found[1]
            share = n - below
            drawn.append(math.exp((1 - share) * math.log(found[0]) + share * math.log(found[1])))
        if name.startswith("hdsmc"):
            glow(axis, steps, drawn, m.colour, width=1.5)
        else:
            axis.plot(steps, drawn, color=m.colour, linewidth=1.5, linestyle=(0, (3.2, 1.8)), zorder=3.5)
        for (n, count), some in of.items():
            if n != name:
                continue
            values = []
            for run in some:
                q = run["measured"][-1]
                e, a, m4 = q["at_the_start"]
                d0, sq = m4 - 5.0 / 3.0 * e * e, 2.0 / 3.0 * a * a
                values.append(q["stress_left"] - q["boltzmann_leaves"][0] if which == "stress" else q["fourth_moment"] - 5.0 / 3.0 * e * e - moments.exact(TIME, d0, sq))
            mean, error = stored.mean_and_error(values)
            if abs(mean) > 2.0 * error:
                axis.errorbar([TIME / count], [abs(mean)], yerr=[[min(2 * error, 0.8 * abs(mean))], [2 * error]], linestyle="none", elinewidth=0.9, zorder=6, **m.points(4.6))
    axis.xaxis.set_major_locator(FixedLocator([0.1, 0.25, 0.5, 1.0]))
    axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
    axis.xaxis.set_minor_locator(NullLocator())
    axis.yaxis.set_minor_locator(NullLocator())
    axis.set_xlabel("length of a step, in mean collision times", fontsize=7.0)
    for name, x, y in LABELS[which]:
        badge(axis, x, y, method(name), size=6.4, name=method(name).short, colour=mixed(method(name).colour, INK, 0.25))
    headline(axis, letter, title, under, left=-18.0)


def sizes(axis):
    of = collections.defaultdict(dict)
    for run in runs_of("L"):
        of[run["particles"], run["zeta"]][run["contestant"]] = run["seconds_per_step"]
    sizes = sorted({k[0] for k in of})
    axis.set_xscale("log")
    for name in FOUR:
        m = method(name)
        y = [np.mean([of[n, z]["bird-batches"] / of[n, z][name] for z in (0.3, 0.5)]) for n in sizes]
        axis.plot(sizes, y, color=m.colour, linewidth=1.5, zorder=3, linestyle="-" if name.startswith("hdsmc") else (0, (3.2, 1.8)), **{k: v for k, v in m.points(4.8).items() if k != "color"})
        print(name, ["%.2f" % v for v in y])
    axis.axhline(1.0, color=INK, linewidth=1.0)
    axis.set_ylim(0.8, 4.0)
    axis.set_yticks([1, 2, 3])
    axis.set_yticklabels(["as fast\nas Bird", "2×", "3×"], linespacing=1.1)
    axis.set_xticks(sizes)
    axis.set_xticklabels(["1M", "10M", "100M", "1B"])
    axis.xaxis.set_minor_locator(NullLocator())
    axis.set_xlabel("particles, in one cell", fontsize=7.0)
    headline(axis, "d", "In one cell, about as fast", "Times as fast as Bird's scheme in batches", left=-32.0)


def waves(axis, what, every):
    axis.grid(False)
    for row, (said, gas, mach, zeta) in enumerate(WAVES):
        y = -row
        axis.axhline(y - 0.5, color=HAIR, linewidth=0.6, dashes=(1, 3), zorder=0.4)
        bird = every[gas, "bird-batches", mach, zeta]
        for k, name in enumerate(FOUR):
            m = method(name)
            runs = every[gas, name, mach, zeta]
            fewest = min(int((r["contestant"].split("-") + ["1"])[2]) for r in runs)
            runs = [r for r in runs if int((r["contestant"].split("-") + ["1"])[2]) == fewest]
            at = y + 0.27 - 0.18 * k
            if what == "thickness":
                a, da = stored.mean_and_error([1.0 / r["path_over_thickness"] for r in runs])
                b, db = stored.mean_and_error([1.0 / r["path_over_thickness"] for r in bird])
                value, error = 100.0 * (a / b - 1.0), 200.0 * math.hypot(da, db) / b
                axis.errorbar([value], [at], xerr=[error if np.isfinite(error) else 0.0], linestyle="none", elinewidth=1.0, zorder=5, **m.points(4.8))
            else:
                seconds = lambda some: np.median([r["seconds_to_the_end"] for r in some])
                value = seconds(bird) / seconds(runs)
                axis.plot([1.0, value], [at, at], color=mixed(m.colour, "#ffffff", 0.35), linewidth=1.6, zorder=3, solid_capstyle="butt")
                axis.plot([value], [at], linestyle="none", zorder=5, **m.points(4.8))
            print(what, said, name, "in %d parts" % fewest, "%.2f" % value, "" if what != "thickness" else "+- %.2f" % error)
        if what == "thickness":
            axis.annotate(said, (0, y), xycoords=("axes fraction", "data"), xytext=(-6, 0), textcoords="offset points", ha="right", va="center", fontsize=7.2)
    axis.set_yticks([])
    axis.set_ylim(-len(WAVES) + 0.5, 0.5)


def main():
    figure = plt.figure(figsize=(TWO, 0.84 * TWO))
    top = figure.add_gridspec(1, 3, left=0.022, right=0.985, top=0.885, bottom=0.555, wspace=0.34, width_ratios=[1.0, 1.0, 1.0])
    low = [figure.add_axes(place) for place in ([0.066, 0.085, 0.255, 0.305], [0.495, 0.085, 0.205, 0.305], [0.745, 0.085, 0.240, 0.305])]
    rounds(figure.add_subplot(top[0]))
    errors(figure.add_subplot(top[1]), "stress", "b", "The stress: the same error", "Off after two mean collision times")
    errors(figure.add_subplot(top[2]), "fourth", "c", "The fourth moment: not the same", "Off after two mean collision times")
    sizes(low[0])
    every = shock_data.waves("stages-H100-*.json")
    waves(low[1], "thickness", every)
    low[1].axvline(0.0, color=INK, linewidth=1.0, zorder=2)
    low[1].set_xlabel("%, over the thickness of Bird's wave", fontsize=7.0)
    headline(low[1], "e", "A shock wave: the same", "Thickness. Last row: one run of each", left=-76.0)
    waves(low[2], "speed", every)
    low[2].axvline(1.0, color=INK, linewidth=1.0, zorder=2)
    low[2].set_xlabel("times as fast as Bird, to the end of the wave", fontsize=7.0)
    headline(low[2], "f", "Its time: not the same", "In the fewest parts; cells of 500")
    save(figure, "beside")


if __name__ == "__main__":
    main()
