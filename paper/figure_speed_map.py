"""Every speed that was measured: figures/speed-all.pdf.

    uv run python figure_speed_map.py

A dot is one setting on the card: a gas, a size, a cell, a step, a cost of
a collision. How many times as fast as Bird's scheme in batches H-DSMC is
in it, at the same step or for the same time of the gas, from
data/speeds.csv (speeds.py). The hill behind the dots is how they lie, and
the line in it the middle one of them.
"""

import csv
import os

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import style
from style import HERE, HAIR, INK, QUIET, TWO, badge, headline, mixed, plt, save

FLOWS = ("F", "G", "H", "M", "R", "S", "T")


def a_flow(r):
    return r["block"][0] in FLOWS or r["block"] == "B2"


def in_parts(r):
    return r["block"][0] == "P" and len(r["method"].split("-")) > 2


ROWS = (
    ("One cell of gas", "its collisions", lambda r: r["block"] in ("A", "B", "D", "D2", "E"), "over_batches"),
    ("A costly collision", "one cell of gas", lambda r: r["block"] == "C", "over_batches"),
    ("Whole flows", "their collisions alone", a_flow, "collisions_over_batches"),
    ("Whole flows", "flight, sort and collisions", a_flow, "over_batches"),
    ("Past a cylinder", "flight, sort and collisions", lambda r: r["flow"] == "stream", "over_batches"),
    ("Real argon", "a step in one piece", lambda r: r["block"][0] == "P" and not in_parts(r), "over_batches"),
    ("Real argon", "a step in parts, no waiting", lambda r: in_parts(r) and r["rounds_wait"] != "yes", "over_batches"),
    ("Real argon", "a step in parts, rounds that wait", lambda r: in_parts(r) and r["rounds_wait"] == "yes", "over_batches"),
)
TICKS = (0.5, 1, 1.5, 2, 3, 4, 5)


def swarm(values, width, most):
    """How far each dot is moved aside, so that none lies on another."""
    order = np.argsort(values)
    placed, out = [], np.zeros(len(values))
    for i in order:
        x = values[i]
        near = [(a, b) for a, b in placed if abs(a - x) < width]
        for k in range(400):
            aside = (k + 1) // 2 * 0.25 * width * (1 if k % 2 else -1)
            if all((a - x) ** 2 + (b - aside) ** 2 >= width * width * 0.98 for a, b in near):
                break
        placed.append((x, aside))
        out[i] = aside
    big = np.abs(out).max()
    return out * min(1.0, most / big) if big > 0 else out


def hill(values, at, wide):
    return np.exp(-0.5 * ((at[:, None] - np.asarray(values)[None, :]) / wide) ** 2).sum(axis=1)


def main():
    with open(os.path.join(HERE, "data", "speeds.csv")) as f:
        rows = [r for r in csv.DictReader(f) if r["method"].startswith(("hdsmc-2", "hdsmc-3"))]
    figure, axis = plt.subplots(figsize=(TWO, 0.86 * TWO))
    figure.subplots_adjust(left=0.235, right=0.935, bottom=0.071, top=0.915)
    axis.grid(False)
    low, high = np.log2(0.4), np.log2(6.0)
    axis.set_xlim(low, high)
    axis.set_ylim(-0.55, 2.0 * len(ROWS) - 0.35)
    size = axis.transData.inverted().transform([(0, 0), (1, 1)])
    per_x, per_y = size[1] - size[0]
    dot = 4.0 * figure.dpi / 72.0
    for t in TICKS:
        axis.axvline(np.log2(t), color=INK if t == 1 else "#eceef3", linewidth=1.1 if t == 1 else 0.8, zorder=0.5)
    n = 0
    for k, (title, under, test, column) in enumerate(ROWS):
        of_the_row = 2.0 * (len(ROWS) - 1 - k) + 0.45
        for j, name in enumerate(("hdsmc-2", "hdsmc-3")):
            m = style.method(name)
            values = np.array([np.log2(float(r[column])) for r in rows if style.method(r["method"]) is m and test(r) and r[column]])
            n += len(values) if column == "over_batches" else 0
            middle = of_the_row + (0.43 if j == 0 else -0.43)
            at = np.linspace(low, high, 900)
            shape = hill(values, at, 0.055)
            shape = 0.40 * shape / shape.max()
            axis.fill_between(at, middle - shape, middle + shape, where=shape > 0.004, color=m.colour, alpha=0.13, linewidth=0, zorder=1)
            axis.plot(at, np.where(shape > 0.004, middle + shape, np.nan), color=m.colour, alpha=0.45, linewidth=0.7, zorder=1.5)
            axis.plot(at, np.where(shape > 0.004, middle - shape, np.nan), color=m.colour, alpha=0.45, linewidth=0.7, zorder=1.5)
            aside = swarm(values / per_x, dot, 0.36 / per_y) * per_y
            axis.scatter(values, middle + aside, s=15, color=m.colour, edgecolor="white", linewidth=0.55, zorder=3, alpha=0.95)
            half = np.median(values)
            axis.plot([half, half], [middle - 0.40, middle + 0.40], color=INK, linewidth=1.5, zorder=4, solid_capstyle="round")
            axis.annotate("%.1f" % 2 ** half, (1.0, middle), xycoords=("axes fraction", "data"), xytext=(22, 0), textcoords="offset points", ha="right",
                          va="center_baseline", fontfamily=style.BOLD, fontsize=8.6, color=mixed(m.colour, INK, 0.25), annotation_clip=False)
            badge(axis, -0.022, middle, m, size=6.8, xycoords=("axes fraction", "data"))
        put = dict(xycoords=("axes fraction", "data"), textcoords="offset points", ha="right", annotation_clip=False)
        axis.annotate(title, (-0.048, of_the_row), xytext=(0, 2.2), fontfamily=style.BOLD, fontsize=8.0, **put)
        axis.annotate(under, (-0.048, of_the_row), xytext=(0, -7.6), fontsize=6.5, color=QUIET, **put)
        if k:
            axis.axhline(of_the_row + 1.0, color=HAIR, linewidth=0.6, dashes=(1, 3), zorder=0.4, dash_capstyle="round")
    axis.annotate("as fast as Bird", (0.0, 1.0), xycoords=("data", "axes fraction"), xytext=(-5, -2), textcoords="offset points", ha="right", va="top", fontsize=6.8, color=QUIET)
    axis.xaxis.set_major_locator(FixedLocator([np.log2(t) for t in TICKS]))
    axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g×" % round(2 ** v, 2)))
    axis.yaxis.set_major_locator(NullLocator())
    axis.set_xlabel("Times as fast as Bird's scheme in batches, on the same card and for the same gas")
    headline(axis, "", "Every speed that was measured", "%d speeds of H-DSMC at its orders 2 and 3, a dot for each. The bar and the number on the right are the middle of a row." % n, left=-12.5, above=1.0)
    save(figure, "speed-all")


if __name__ == "__main__":
    main()
