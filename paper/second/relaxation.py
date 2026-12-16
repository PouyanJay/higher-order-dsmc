"""A relaxation far from equilibrium, known for all time:
figures-2/relaxation.pdf.

    uv run python second/relaxation.py

Test 3: the solution of Bobylev and of Krook and Wu for Maxwell molecules,
from the start at which no molecule is at rest. (a) The exact gas, as its
distribution of speeds over that of equilibrium; (b) the share of the fast particles, exact
and after steps of half a mean collision time; (c) and (d) how far the
fourth moment of the speed is off, measured and as each method is to give
it. A million particles, 160 gases.
"""

import json
import os

import numpy as np

from look import FULL, INK, NAVY, ROOT, SIGNED, SIZE, SOFT, bar, beside, flat, levels, method, painted, plain, plt, put, save, title, words

from figure_relaxation import FAST, FOURTH, STEP, over_equilibrium



def the_gas(figure, axis):
    """The ratio of the exact distribution to that of equilibrium."""
    time, speed = np.linspace(0, 9, 900), np.linspace(0, 5, 900)
    t, v = np.meshgrid(time, speed)
    ratio = np.maximum(over_equilibrium(v, t), 1e-6)
    painted(axis, time, speed, np.log2(ratio), SIGNED, -2, 2)
    levels(axis, time, speed, ratio, {0.25: None, 0.5: (3.2, 4.2), 0.8: (7.4, 4.25), 0.9: (8.3, 3.85)}, colour=NAVY)
    levels(axis, time, speed, ratio, {1.1: (4.6, 1.75), 1.2: (2.6, 1.75), 1.3: (0.5, 1.75)}, colour=NAVY)
    levels(axis, time, speed, ratio, {1.0: (4.0, 2.9)}, colour=INK, width=0.95)
    axis.axhline(3.5, color=INK, linewidth=0.9, dashes=(3.2, 2.2), zorder=4)
    words(axis, "fast above this line", (8.8, 3.27), INK, SIZE - 0.2, ha="right")
    words(axis, "too few", (0.22, 4.72), "white", ha="left")
    words(axis, "too many", (3.6, 1.95), INK, ha="left")
    words(axis, "too few", (0.22, 0.28), "white", ha="left")
    flat(axis)
    axis.set_xlim(0, 9)
    axis.set_ylim(0, 5)
    plain(axis, "x", [0, 3, 6, 9])
    plain(axis, "y", [0, 1, 2, 3, 4, 5])
    axis.set_ylabel("speed, in thermal speeds")
    title(axis, "a", "molecules of each speed, over equilibrium")


def fast(axis, curves, lines):
    line = next(l for l in lines if l["quantity"] == FAST)
    axis.axhline(6.574, color=SOFT, linewidth=0.8, dashes=(3.2, 2.2))
    beside(axis, "in equilibrium", (0.0, 6.574), (2, 6), SOFT)
    axis.plot(line["x"], 1e3 * np.array(line["y"]), color=INK, linewidth=1.0, zorder=3)
    for name in ("nanbu", "hdsmc-3"):
        m, c = method(name), curves[FAST, name, STEP]
        axis.errorbar([p["x"] for p in c], [1e3 * p["measured"]["mean"] for p in c], yerr=[2e3 * p["measured"]["error"] for p in c], elinewidth=0.8, zorder=6, **m.points(3.7))
    beside(axis, "Nanbu, ahead of time", (4.75, 5.35), (0, 0), method("nanbu").word, ha="right")
    beside(axis, "H-DSMC 3, on the exact line", (3.6, 4.1), (4, -5), method("hdsmc-3").word)
    axis.set_xlim(-0.2, 9.2)
    axis.set_ylim(0.6, 7.3)
    plain(axis, "y", [1, 2, 3, 4, 5, 6])
    plain(axis, "x", [0, 3, 6, 9])
    title(axis, "b", "of a thousand, how many are beyond 3.5")


def off(axis, curves, names, letter, words_, limits, ticks, apart=0.0):
    axis.axhline(0, color=INK, linewidth=0.8, zorder=2)
    for name in names:
        m, c = method(name), curves[FOURTH, name, STEP]
        x = np.array([p["x"] for p in c])
        if name != "bird":
            axis.plot(x, [p["predicted"] - p["exact"] for p in c], color=m.colour, zorder=3)
        axis.errorbar(x + apart * (names.index(name) - 1), [p["off"]["mean"] for p in c], yerr=[2 * p["off"]["error"] for p in c], elinewidth=0.7, zorder=6, **m.points(3.4))
    axis.set_xlim(-0.2, 9.2)
    axis.set_ylim(*limits)
    plain(axis, "x", [0, 3, 6, 9])
    plain(axis, "y", ticks, ["exact" if v == 0 else ("+%g" % v if v > 0 else "−%g" % -v) for v in ticks])
    axis.set_xlabel("time, in mean collision times")
    title(axis, letter, words_)


def main():
    with open(os.path.join(ROOT, "results", "test-3.json")) as f:
        test = json.load(f)["ok"]
    curves = {(c["quantity"], c["method"], c["collision_fraction"]): c["points"] for c in test["curves"]}
    figure = plt.figure(figsize=(FULL, 0.745 * FULL))
    wide, high = 0.400, 0.290
    the_gas(figure, put(figure, 0.062, 0.032, wide, high))
    bar(figure, 0.474, 0.047, 0.0125, 0.260, SIGNED, "", "", upright=True, ticks=[(k / 4.0, text) for k, text in enumerate(("¼", "½", "1", "2", "4"))])
    fast(put(figure, 0.590, 0.032, wide, high), curves, test["lines"])
    one, two = put(figure, 0.062, 0.400, wide, high), put(figure, 0.590, 0.400, wide, high)
    off(one, curves, ("bird", "hdsmc-2", "hdsmc-3", "nanbu"), "c", "error of the fourth moment", (-0.009, 0.088), [0, 0.02, 0.04, 0.06, 0.08])
    beside(one, "Nanbu", (4.5, 0.0705), (7, 2), method("nanbu").word)
    beside(one, "the others", (6.2, 0.0), (0, 8), ha="center")
    off(two, curves, ("bird", "hdsmc-2", "hdsmc-3"), "d", "the same, ten times enlarged", (-0.0072, 0.0034), [-0.006, -0.004, -0.002, 0, 0.002], apart=0.13)
    beside(two, "H-DSMC 2", (6.0, -0.0041), (5, -8), method("hdsmc-2").word)
    beside(two, "H-DSMC 3", (1.0, 0.0024), (0, 4), method("hdsmc-3").word, ha="center")
    beside(two, "Bird", (7.6, 0.0021), (0, 4), method("bird").word, ha="center")
    save(figure, "relaxation")


if __name__ == "__main__":
    main()
