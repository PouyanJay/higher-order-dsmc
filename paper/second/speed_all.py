"""Every speed that was measured: figures-2/speed-all.pdf.

    uv run python second/speed_all.py

A dot is one setting on the card: a gas, a size, a cell, a step, a cost of
a collision. How many times as fast as Bird's scheme in batches H-DSMC is
in it, at the same step or for the same time of the gas, from
data/speeds.csv (speeds.py). The shape behind the dots is how they lie,
and the line in it the middle one of them.
"""

import csv
import os

import numpy as np

from look import FULL, GROUND, INK, PAPER, SIZE, SOFT, method, mixed, plain, plt, put, save, title
from matplotlib.patches import Rectangle

from figure_speed_map import ROWS, hill, swarm

TICKS = (0.5, 1, 1.5, 2, 3, 4, 5)


def main():
    with open(os.path.join(PAPER, "data", "speeds.csv")) as f:
        rows = [r for r in csv.DictReader(f) if r["method"].startswith(("hdsmc-2", "hdsmc-3"))]
    figure = plt.figure(figsize=(FULL, 0.885 * FULL))
    axis = put(figure, 0.225, 0.034, 0.705, 0.795)
    axis.grid(False)
    axis.set_facecolor("white")
    low, high = np.log2(0.4), np.log2(6.0)
    axis.set_xlim(low, high)
    axis.set_ylim(-0.50, 2.0 * len(ROWS) - 0.60)
    size = axis.transData.inverted().transform([(0, 0), (1, 1)])
    per_x, per_y = size[1] - size[0]
    dot = 3.5 * figure.dpi / 72.0
    n = 0
    for k, (name_, under, test, column) in enumerate(ROWS):
        middle_ = 2.0 * (len(ROWS) - 1 - k) + 0.45
        axis.add_patch(Rectangle((low, middle_ - 0.90), high - low, 1.80, facecolor=GROUND, edgecolor="none", zorder=0.2))
        for j, name in enumerate(("hdsmc-2", "hdsmc-3")):
            m = method(name)
            values = np.array([np.log2(float(r[column])) for r in rows if method(r["method"]) is m and test(r) and r[column]])
            n += len(values) if column == "over_batches" else 0
            middle = middle_ + (0.43 if j == 0 else -0.43)
            at = np.linspace(low, high, 900)
            shape = hill(values, at, 0.055)
            shape = 0.39 * shape / shape.max()
            axis.fill_between(at, middle - shape, middle + shape, where=shape > 0.004, color=m.colour, alpha=0.20, linewidth=0, zorder=1)
            aside = swarm(values / per_x, dot, 0.35 / per_y) * per_y
            axis.plot(values, middle + aside, zorder=3, **m.points(3.3, markeredgewidth=0.4))
            half = np.median(values)
            axis.plot([half, half], [middle - 0.40, middle + 0.40], color=INK, linewidth=1.3, zorder=4)
            put_ = dict(xycoords=("axes fraction", "data"), textcoords="offset points", va="center_baseline", annotation_clip=False)
            axis.annotate("%.1f×" % 2 ** half, (1.0, middle), xytext=(27, -0.3), ha="right", fontsize=SIZE + 0.4, color=m.word, **put_)
            if k == 0:
                axis.annotate(m.name, (0.0, middle), xytext=(5, -0.3), ha="left", fontsize=SIZE - 0.4, color=m.word, **put_)
        put_ = dict(xycoords=("axes fraction", "data"), textcoords="offset points", ha="right", annotation_clip=False)
        axis.annotate(name_, (0.0, middle_), xytext=(-7, 2.0), fontsize=SIZE + 0.2, **put_)
        axis.annotate(under, (0.0, middle_), xytext=(-7, -8.2), fontsize=SIZE - 1.0, color=SOFT, **put_)
    for t in TICKS:
        axis.axvline(np.log2(t), color=INK if t == 1 else "white", linewidth=0.8 if t == 1 else 0.9, zorder=2.2 if t == 1 else 0.5)
    plain(axis, "x", [np.log2(t) for t in TICKS], ["%g×" % t if t != 1 else "as Bird" for t in TICKS])
    plain(axis, "y", [])
    axis.set_xlabel("times as fast as Bird's scheme in batches, on the same card and for the same gas")
    title(axis, "", "%d measured speeds, a dot for each" % n)
    save(figure, "speed-all")


if __name__ == "__main__":
    main()
