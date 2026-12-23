"""Where H-DSMC pays, and why: figures-2/where.pdf.

    uv run python second/where.py

(a) How many times as fast as the faster way of running Bird's scheme a
whole flow is with H-DSMC, by how many particles there are in a cell, how
many in the gas, and what a collision costs; (b) the same for every flow
whose collisions were timed apart, against the share of the time that
Bird's scheme spends on its collisions. The curves are what a gain in the
collisions alone is worth in the whole flow.

The flows of argon are read through paper/speeds.py, and the molecules that
turn (nitrogen and carbon dioxide, the order 3 only) through
second/molecules.py, with its rules: the same numbers as in its table of
the speed.
"""

import csv
import os

import numpy as np
from matplotlib.patches import FancyBboxPatch

from look import FULL, GROUND, INK, PAPER, PERI, SIZE, SOFT, Method, beside, method, names, plain, plt, put, ramp, save, title, words

from figure_where import APART, CELLS, LIMIT, ROWS, ratio_of, shares
from molecules import timings

# Slower than Bird is warm, faster is cool.
WORTH = ramp("worth", "#a3261f", "#e8705f", "#f7c3b8", "#f6f6fa", "#b9c1f3", "#5c69dd", "#232f9e")
KINDS = {0: "a cheap collision", 3: "argon, force of\nLennard-Jones", 6: "argon,\nits own force"}
TURNING = Method("molecules that turn, H-DSMC 3", PERI[6], "D")


def tiles(axis):
    with open(os.path.join(PAPER, "data", "speeds.csv")) as f:
        rows = list(csv.DictReader(f))
    axis.grid(False)
    axis.set_facecolor("white")
    axis.set_xlim(-0.02, len(CELLS) + 0.02)
    axis.set_ylim(len(ROWS) + 2 * APART, 0)
    box = lambda x, y, wide, colour: axis.add_patch(FancyBboxPatch((x, y), wide, 0.86, boxstyle="round,pad=0,rounding_size=0.05", facecolor=colour, edgecolor="none"))
    for j, (_, size, what, particles) in enumerate(ROWS):
        top = j + APART * (j // 3)
        for i, cell in enumerate(CELLS):
            found = [ratio_of(rows, what, particles, cell, order) for order in (2, 3)]
            if found[0] is None:
                box(i + 0.04, top + 0.07, 0.92, GROUND)
                continue
            for k, ratio in enumerate(found):
                tint = WORTH(0.5 + 0.5 * np.clip(np.log2(ratio) / LIMIT, -1, 1))
                box(i + 0.04 + 0.47 * k, top + 0.07, 0.45, tint)
                words(axis, "%.2f" % ratio, (i + 0.265 + 0.47 * k, top + 0.515), "white" if np.dot(tint[:3], (0.299, 0.587, 0.114)) < 0.56 else INK, SIZE - 0.5, va="center_baseline")
        put_ = dict(xycoords=("axes fraction", "data"), textcoords="offset points", ha="right", va="center", annotation_clip=False)
        axis.annotate(size, (0, top + 0.5), xytext=(-5, 0), fontsize=SIZE - 0.7, color=SOFT, **put_)
        if j in KINDS:
            axis.annotate(KINDS[j], (0, top + 1.5), xytext=(-54, 0), fontsize=SIZE, linespacing=1.2, **put_)
    for i, order in enumerate((2, 3)):
        m = method("hdsmc-%d" % order)
        axis.annotate("order %d" % order, (0.265 + 0.47 * i, 0), xytext=(0, 3.5), textcoords="offset points", ha="center", fontsize=SIZE - 1.0, color=m.word, annotation_clip=False)
    plain(axis, "y", [])
    plain(axis, "x", [i + 0.5 for i in range(len(CELLS))], ["50", "500", "5,000", "50,000", "500,000", "5 million"])
    axis.set_xlabel("particles in a cell")
    title(axis, "a", "times as fast as Bird's scheme, a whole flow", up=14.5)


def why(axis):
    s = np.linspace(0, 1, 300)
    axis.set_yscale("log", base=2)
    axis.set_xlim(0.1, 1.015)
    axis.set_ylim(0.66, 3.25)
    for gain in (1.5, 2.0, 3.0):
        y = 1.0 / (1.0 - s + s / gain)
        axis.plot(s, y, color=PERI[3], linewidth=1.0, zorder=1.5)
        at = 0.735
        words(axis, "collisions %g× as fast" % gain if gain == 3 else "%g×" % gain, (at, 1.0 / (1.0 - at + at / gain)), PERI[5], SIZE - 0.8, bbox=dict(facecolor=GROUND, edgecolor="none", pad=0.8))
    axis.axhline(1.0, color=INK, linewidth=0.7, zorder=1.5)
    words(axis, "as fast as Bird", (0.735, 0.945), INK, SIZE - 0.6)
    found = list(shares())
    for order in (2, 3):
        axis.plot([f[2] for f in found if f[1] == order], [f[3] for f in found if f[1] == order], zorder=3 + order, **method("hdsmc-%d" % order).points(4.0))
    turning = timings()
    axis.plot([r["share"] for r in turning], [r["times"] for r in turning], zorder=7, **TURNING.points(5.4))
    vortex = next(f for f in found if f[0][1] == "R" and f[0][7] < 100 and f[0][5] > 10**8 and f[1] == 2)
    beside(axis, "42 particles in a cell: slower than Bird", (vortex[2], vortex[3]), (7, -3), SOFT, SIZE - 0.5)
    names(axis, ("hdsmc-2", "hdsmc-3", (TURNING, None)), (0.03, 0.92), gap=10.5)
    plain(axis, "x", [0.2, 0.4, 0.6, 0.8, 1.0], ["20%", "40%", "60%", "80%", "100%"])
    plain(axis, "y", [0.75, 1, 1.5, 2, 3], ["0.75×", "1×", "1.5×", "2×", "3×"])
    axis.set_xlabel("share of the time that Bird's scheme spends on its collisions")
    title(axis, "b", "why: there is only as much to gain as the collisions take")
    print("%d dots in %d flows" % (len(found), len(found) // 2))
    for r in turning:
        print("%s %g K %.0e in cells of %d: %.5f of Bird's time on the collisions, %.2f times as fast" % (r["gas"], r["kelvin"], r["particles"], r["per_cell"], r["share"], r["times"]))


def main():
    figure = plt.figure(figsize=(FULL, 0.900 * FULL))
    tiles(put(figure, 0.235, 0.050, 0.755, 0.400))
    why(put(figure, 0.052, 0.555, 0.938, 0.285))
    save(figure, "where")


if __name__ == "__main__":
    main()
