"""H-DSMC beside the time relaxed method: figures-2/relaxed.pdf.

    uv run python second/relaxed.py

The gas of Test 17 (Maxwell molecules far from equilibrium, looked at
after five mean collision times) after steps of each length: (a) the
fourth moment of the speed, measured and as each method is to give it;
(b) how far the share of fast particles is off; (c) what the steps cost,
in pairs put to the test and particles replaced.
"""

import numpy as np

from look import FULL, INK, SIZE, SOFT, Method, beside, method, mixed, names, plain, plt, put, save, title, words

from figure_relaxed import COST, read, smooth

# The time relaxed method has hollow marks and a warm ramp of its own.
RELAXED = {
    "trmc-1": Method("time relaxed 1", "#e3a21a", "^", True),
    "trmc-2": Method("time relaxed 2", "#b9740f", "v", True),
    "trmc-3": Method("time relaxed 3", "#7d4708", "o", True),
}
EVERY = ("trmc-1", "trmc-2", "trmc-3", "nanbu", "hdsmc-2", "hdsmc-3", "bird")


def of(name):
    return RELAXED.get(name) or method(name)


def steps(axis):
    axis.set_xscale("log")
    axis.set_xlim(0.085, 6.2)
    plain(axis, "x", [0.1, 0.25, 0.5, 1, 2.5, 5])
    axis.set_xlabel("length of a step, in mean collision times")


def moments(axis, curves, parameters):
    which = "the fourth moment of the speed"
    exact, rest = curves[which, "bird"]["points"][0]["exact"], parameters["fourth_moment_in_equilibrium"]
    axis.axhline(exact, color=INK, linewidth=0.8, zorder=1.2)
    axis.axhline(rest, color=SOFT, linewidth=0.8, dashes=(3.2, 2.2), zorder=1.2)
    for name in EVERY:
        m, points = of(name), curves[which, name]["points"]
        x = np.array([p["x"] for p in points])
        axis.plot(*smooth(x, np.array([p["predicted"] for p in points])), color=m.colour, zorder=3)
        axis.errorbar(x, [p["measured"]["mean"] for p in points], yerr=[2 * p["measured"]["error"] for p in points], elinewidth=0.8, zorder=6, **m.points(4.0))
    steps(axis)
    axis.set_ylim(14.50, 15.05)
    plain(axis, "y", [14.5, 14.6, 14.7, 14.8, 14.9, 15.0], ["14.5", "14.6", "14.7", "14.8", "14.9", "15"])
    beside(axis, "the gas in equilibrium", (0.092, rest), (0, 6), SOFT)
    beside(axis, "exact", (5.9, exact), (0, -7), INK, ha="right")
    names(axis, [(of(n), None) for n in EVERY], (0.045, 0.80), gap=10.4)
    title(axis, "a", "fourth moment of the speed after 5 mean collision times")


def off(axis, curves):
    which = "the share of the particles that are faster than 3.5 thermal speeds"
    scale = 100.0 / curves[which, "bird"]["points"][0]["exact"]
    axis.axhline(0, color=INK, linewidth=0.7, zorder=2)
    for name in EVERY:
        m, points = of(name), curves[which, name]["points"]
        x, y = np.array([p["x"] for p in points]), np.array([scale * p["off"]["mean"] for p in points])
        axis.plot(x, y, color=m.colour, linewidth=0.9, zorder=3)
        axis.errorbar(x, y, yerr=[2 * scale * p["off"]["error"] for p in points], elinewidth=0.8, zorder=6, **m.points(3.5))
    steps(axis)
    axis.set_ylim(-2.5, 36)
    plain(axis, "y", [0, 10, 20, 30], ["exact", "+10%", "+20%", "+30%"])
    title(axis, "b", "fast particles come too soon")


def costs(axis, curves):
    axis.grid(False, axis="y")
    rows = [("hdsmc-3", 0.5)] + [("trmc-3", s) for s in (0.1, 0.5, 1.0, 2.5, 5.0)]
    for row, (name, step) in enumerate(rows):
        pair, replaced = (next(p["measured"]["mean"] for p in curves[q, name]["points"] if p["x"] == step) for q in COST)
        m = of(name)
        axis.barh(-row, pair, height=0.60, color=m.colour, linewidth=0, zorder=3)
        if replaced > 1e-6:
            axis.barh(-row, replaced, left=pair + 0.003, height=0.60, color=mixed(m.colour, "#ffffff", 0.55), linewidth=0, zorder=3)
    plain(axis, "y", [-k for k in range(len(rows))], ["H-DSMC 3, any step"] + ["time relaxed 3, step %g" % s for _, s in rows[1:]])
    axis.set_ylim(-len(rows) + 0.45, 0.55)
    axis.set_xlim(0, 0.56)
    plain(axis, "x", [0, 0.25, 0.5])
    axis.set_xlabel("for each particle in a collision time")
    words(axis, "pairs tested", (0.25, 0.0), "white", SIZE - 0.6)
    words(axis, "particles replaced", (0.205, -5.0), SOFT, SIZE - 0.6, ha="left")
    title(axis, "c", "the work of each")


def main():
    parameters, curves = read()
    figure = plt.figure(figsize=(FULL, 0.590 * FULL))
    moments(put(figure, 0.046, 0.034, 0.465, 0.492), curves, parameters)
    off(put(figure, 0.718, 0.034, 0.272, 0.197), curves)
    costs(put(figure, 0.718, 0.339, 0.272, 0.187), curves)
    save(figure, "relaxed")


if __name__ == "__main__":
    main()
