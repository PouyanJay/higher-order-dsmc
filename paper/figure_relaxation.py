"""A relaxation far from equilibrium, known for all time:
figures/relaxation.pdf.

    uv run python figure_relaxation.py

Test 3: the solution of Bobylev and of Krook and Wu for Maxwell molecules,
from the start at which no molecule is at rest. (a) The exact gas, as its
distribution of speeds over that of equilibrium; (b) the share of the fast
particles, exact and after steps of half a mean collision time; (c) and
(d) how far the fourth moment of the speed is off, measured and as each
method is to give it. A million particles, 160 gases.
"""

import json
import os

import numpy as np
from matplotlib.ticker import FuncFormatter

import style
from style import BOLD, FAINT, HAIR, INK, MEDIUM, QUIET, ROOT, SIGNED, TWO, badge, glow, headline, method, mixed, plt, said, save

FOURTH = "the fourth moment of the speed"
FAST = "the share of the particles that are faster than 3.5 thermal speeds"
STEP = 0.5


def look(name):
    return method("bird-batches" if name == "bird" else name)


def over_equilibrium(speed, time):
    k = 1.0 - 0.4 * np.exp(-time / 6.0)
    v2 = speed * speed
    return k**-1.5 * np.exp(-0.5 * v2 * (1.0 / k - 1.0)) * 0.5 * ((5.0 * k - 3.0) / k + (1.0 - k) / k**2 * v2)


def the_gas(axis, figure):
    time, speed = np.meshgrid(np.linspace(0, 9, 700), np.linspace(0, 5, 700))
    ratio = np.log2(np.maximum(over_equilibrium(speed, time), 1e-9))
    image = axis.imshow(np.clip(ratio, -2, 2), extent=(0, 9, 0, 5), origin="lower", aspect="auto", cmap=SIGNED, vmin=-2, vmax=2, interpolation="bicubic")
    lines = axis.contour(time, speed, ratio, levels=[-3, -2, -1, -0.5, -0.2], colors="white", linewidths=0.7, linestyles="solid", alpha=0.85)
    axis.contour(time, speed, ratio, levels=[0], colors=[INK], linewidths=0.9, alpha=0.7)
    axis.contour(time, speed, ratio, levels=[0.1, 0.3, 0.5], colors="white", linewidths=0.7, alpha=0.85)
    axis.axhline(3.5, color=INK, linewidth=1.0, linestyle=(0, (2.4, 2.0)))
    axis.text(8.85, 3.60, "counted as fast", fontsize=7.0, ha="right", va="bottom", fontfamily=MEDIUM, color=INK)
    axis.text(0.22, 4.52, "too few", fontsize=7.6, fontfamily=BOLD, color="white")
    axis.text(0.22, 1.72, "too many", fontsize=7.6, fontfamily=BOLD, color=mixed("#ee5528", INK, 0.45))
    axis.text(0.22, 0.20, "too few", fontsize=7.6, fontfamily=BOLD, color="white")
    axis.set_xlim(0, 9)
    axis.set_ylim(0, 5)
    axis.grid(False)
    axis.set_yticks([0, 1, 2, 3, 4, 5])
    axis.set_xticks([0, 3, 6, 9])
    axis.set_ylabel("speed, in thermal speeds")
    place = axis.inset_axes([1.035, 0.0, 0.032, 1.0])
    bar = figure.colorbar(image, cax=place)
    bar.outline.set_visible(False)
    bar.set_ticks([-2, -1, 0, 1, 2])
    bar.ax.set_yticklabels(["¼", "½", "1", "2", "4"])
    bar.ax.tick_params(length=0, pad=3)
    headline(axis, "a", "The gas, exactly", "How many molecules have each speed, over how many in equilibrium")


def fast(axis, curves, lines):
    line = next(l for l in lines if l["quantity"] == FAST)
    glow(axis, line["x"], 1e3 * np.array(line["y"]), INK, width=1.3)
    axis.axhline(6.574, color=QUIET, linewidth=0.9, linestyle=(0, (3, 2.4)))
    axis.text(0.05, 6.66, "in equilibrium", fontsize=7.0, color=QUIET, va="bottom")
    for name in ("nanbu", "hdsmc-3"):
        m, c = look(name), curves[FAST, name, STEP]
        axis.errorbar([p["x"] for p in c], [1e3 * p["measured"]["mean"] for p in c], yerr=[2e3 * p["measured"]["error"] for p in c], linestyle="none", elinewidth=0.9, zorder=6 if name == "nanbu" else 7, **m.points(4.4))
    badge(axis, 4.0, 4.9, look("nanbu"), name="Nanbu: ahead of time", side="left", colour=mixed(look("nanbu").colour, INK, 0.2))
    badge(axis, 5.3, 4.28, look("hdsmc-3"), name="H-DSMC 3: on the line", colour=mixed(look("hdsmc-3").colour, INK, 0.2))
    axis.set_xlim(-0.15, 9.2)
    axis.set_ylim(0.6, 7.1)
    axis.set_yticks([1, 2, 3, 4, 5, 6])
    axis.set_xticks([0, 3, 6, 9])
    headline(axis, "b", "The fast molecules appear", "Out of a thousand, how many are beyond 3.5 thermal speeds")


def off(axis, curves, names, letter, title, under, limits, ticks, labels, apart=0.0):
    axis.axhline(0, color=INK, linewidth=1.0, zorder=2)
    for name in names:
        m, c = look(name), curves[FOURTH, name, STEP]
        x = np.array([p["x"] for p in c])
        if name != "bird":
            glow(axis, x, [p["predicted"] - p["exact"] for p in c], m.colour, width=1.4)
        # Side by side where they would lie on one another.
        beside = x + apart * (names.index(name) - 1)
        axis.errorbar(beside, [p["off"]["mean"] for p in c], yerr=[2 * p["off"]["error"] for p in c], linestyle="none", elinewidth=0.9, zorder=6, **m.points(4.4))
    for name, x, y, text, side in labels:
        badge(axis, x, y, look(name), name=text, side=side, colour=mixed(look(name).colour, INK, 0.2))
    axis.set_xlim(-0.15, 9.2)
    axis.set_xticks([0, 3, 6, 9])
    axis.set_ylim(*limits)
    axis.set_yticks(ticks)
    axis.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "exact" if v == 0 else "%+g" % v))
    axis.set_xlabel("time, in mean collision times")
    headline(axis, letter, title, under)


def main():
    with open(os.path.join(ROOT, "results", "test-3.json")) as f:
        test = json.load(f)["ok"]
    curves = {(c["quantity"], c["method"], c["collision_fraction"]): c["points"] for c in test["curves"]}
    figure = plt.figure(figsize=(TWO, 0.80 * TWO))
    grid = figure.add_gridspec(2, 2, left=0.062, right=0.985, top=0.915, bottom=0.085, hspace=0.50, wspace=0.34)
    the_gas(figure.add_subplot(grid[0, 0]), figure)
    fast(figure.add_subplot(grid[0, 1]), curves, test["lines"])
    off(figure.add_subplot(grid[1, 0]), curves, ("bird", "hdsmc-2", "hdsmc-3", "nanbu"), "c", "Nanbu's gas runs ahead", "Error in the fourth moment, at a step of half a mean collision time",
        (-0.012, 0.094), [0, 0.02, 0.04, 0.06, 0.08], (("nanbu", 4.75, 0.0745, "Nanbu", "right"),))
    off(figure.add_subplot(grid[1, 1]), curves, ("bird", "hdsmc-2", "hdsmc-3"), "d", "The same, ten times enlarged", "The lines are what each order is to give, from the theory",
        (-0.0072, 0.0034), [-0.006, -0.004, -0.002, 0, 0.002], (("hdsmc-2", 5.9, -0.0052, "H-DSMC 2", "right"), ("hdsmc-3", 1.2, 0.0027, "H-DSMC 3", "right"), ("bird", 4.6, 0.0027, "Bird", "right")), apart=0.13)
    save(figure, "relaxation")


if __name__ == "__main__":
    main()
