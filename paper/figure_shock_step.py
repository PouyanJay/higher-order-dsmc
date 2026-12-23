"""What the step does to a shock wave: figures/shock-step.pdf.

    uv run python figure_shock_step.py

How far the thickness of the wave is off that of Bird's scheme at its
shortest step, against the step, at Mach 8 and Mach 3.38 in variable hard
spheres (block W1); and the same at one step against the Mach number, in
two gases (block W2).
"""

import math

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import shock_data
import stored
import style
from style import INK, QUIET, TWO, ends, fall, glow, headline, plt, save

FOUR = ("nanbu", "bird-batches", "hdsmc-2", "hdsmc-3")


def off(runs, best):
    """How far the thickness is off, in %, and the error of that."""
    a, da = stored.mean_and_error([1.0 / r["path_over_thickness"] for r in runs])
    b, db = stored.mean_and_error([1.0 / r["path_over_thickness"] for r in best])
    return 100.0 * (a / b - 1.0), 100.0 * math.hypot(da, db) / b


def panel(axis, lines, letter, title, under, shift):
    axis.axhline(0.0, color=INK, linewidth=0.9, zorder=1.2)
    for k, name in enumerate(FOUR):
        rows = np.array(lines[name])
        m = style.method(name)
        if m.badge == "1":
            fall(axis, rows[:, 0], rows[:, 1], m.colour, start=0.30, up=True, upto=0.0)
        glow(axis, rows[:, 0], rows[:, 1], m.colour, 1.6, zorder=2 + 0.3 * k, strength=0.8 if m.badge in "13" else 0.0)
        axis.errorbar(rows[:, 0] * (1.0 + shift * (k - 1.5)), rows[:, 1], yerr=rows[:, 2], linestyle="none", elinewidth=1.0, zorder=5 + k, **m.points(5.0))
    ends(axis, {n: lines[n][-1][1] for n in FOUR}, lines["nanbu"][-1][0])
    axis.xaxis.set_minor_locator(NullLocator())
    headline(axis, letter, title, under)


def main():
    every = shock_data.waves("shock-H100-*.json")
    figure, axes = plt.subplots(1, 3, figsize=(TWO, 0.42 * TWO), sharey=True)
    figure.subplots_adjust(left=0.072, right=0.985, bottom=0.145, top=0.83, wspace=0.11)
    for axis, mach, letter in ((axes[0], 8.0, "a"), (axes[1], 3.38, "b")):
        best = every[("vhs-argon", "bird-batches", mach, 0.1)]
        axis.set_xscale("log")
        axis.set_xlim(0.33, 2.25)
        axis.set_ylim(-9.9, 2.4)
        lines = {n: [(z,) + off(every[("vhs-argon", n, mach, z)], best) for z in (0.4, 0.8, 1.6)] for n in FOUR}
        panel(axis, lines, letter, "Mach %g" % mach, "Against the step, counted behind the wave", 0.016)
        axis.xaxis.set_major_locator(FixedLocator([0.4, 0.8, 1.6]))
        axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
        axis.set_xlabel("Collision fraction of the step")
    axes[0].set_ylabel("Error of the thickness of the wave (%)")
    for axis in axes[:2]:
        axis.annotate("here Nanbu's step\nmust be in two parts", (1.6, axis.get_ylim()[0]), xytext=(-6, 15), textcoords="offset points", fontsize=6.6, color=QUIET, ha="center", linespacing=1.25)
    axis = axes[2]
    axis.set_xlim(1.0, 10.0)
    lines = {n: [] for n in FOUR}
    for mach in sorted({k[2] for k in every}):
        for n in FOUR:
            pairs = [off(every[(g, n, mach, 0.8)], every[(g, "bird-batches", mach, 0.8)]) for g in ("vhs-argon", "vhs-0.72")]
            if n != "bird-batches":
                lines[n].append((mach, sum(p[0] for p in pairs) / 2.0, math.hypot(pairs[0][1], pairs[1][1]) / 2.0))
            else:
                lines[n].append((mach, 0.0, 0.0))
    panel(axis, lines, "c", "Every Mach number", "At the step of 0.8, two gases", 0.0)
    axis.xaxis.set_major_locator(FixedLocator(range(1, 10)))
    axis.set_xlabel("Mach number")
    save(figure, "shock-step")
    for n in FOUR:
        print(n, ["%g: %.2f+-%.2f" % r for r in lines[n]])


if __name__ == "__main__":
    main()
