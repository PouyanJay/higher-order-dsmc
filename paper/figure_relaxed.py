"""H-DSMC beside the time relaxed method: figures/relaxed.pdf.

    uv run python figure_relaxed.py

The gas of Test 17 (Maxwell molecules far from equilibrium, looked at
after five mean collision times) after steps of each length: (a) the
fourth moment of the speed, measured and as each method is to give it;
(b) how far the share of fast particles is off; (c) what the steps cost,
in pairs put to the test and particles replaced.
"""

import json
import os

import numpy as np

import style
from style import BOLD, FAINT, INK, MEDIUM, QUIET, ROOT, TWO, Method, badge, glow, headline, method, mixed, plt, save

# The time relaxed method wears one warm hue, and the order is in its badge.
RELAXED = {
    "trmc-1": Method("Time relaxed, first order", "Time relaxed 1", "1", "#e39a12", "^", hollow=True),
    "trmc-2": Method("Time relaxed, second order", "Time relaxed 2", "2", "#c9780c", "v", hollow=True),
    "trmc-3": Method("Time relaxed, third order", "Time relaxed 3", "3", "#8f5206", "o", hollow=True),
}
OURS = ("nanbu", "hdsmc-2", "hdsmc-3")
COST = ("the pairs put to the acceptance test, for each particle in a mean collision time",
        "the particles replaced by particles of a gas in equilibrium, for each particle in a mean collision time")


def look(name):
    return RELAXED[name] if name in RELAXED else method("bird-batches" if name == "bird" else name)


def read():
    with open(os.path.join(ROOT, "results", "test-17.json")) as f:
        test = json.load(f)["ok"]
    return test["parameters"], {(c["quantity"], c["method"]): c for c in test["curves"]}


def steps(axis):
    axis.set_xscale("log")
    axis.set_xlim(0.085, 6.6)
    axis.set_xticks([0.1, 0.25, 0.5, 1, 2.5, 5])
    axis.set_xticklabels(["0.1", "0.25", "0.5", "1", "2.5", "5"])
    axis.set_xlabel("length of a step, in mean collision times")


def smooth(x, y):
    """A curve through a few points that does not overshoot them, in the
    logarithm of the step: cubics with the slopes of Fritsch and Carlson."""
    u = np.log(x)
    h, d = np.diff(u), np.diff(y) / np.diff(u)
    slope = np.zeros_like(u)
    slope[0], slope[-1] = d[0], d[-1]
    for i in range(1, len(u) - 1):
        if d[i - 1] * d[i] > 0:
            a, b = 2 * h[i] + h[i - 1], h[i] + 2 * h[i - 1]
            slope[i] = (a + b) / (a / d[i - 1] + b / d[i])
    fine = np.linspace(u[0], u[-1], 200)
    k = np.clip(np.searchsorted(u, fine, side="right") - 1, 0, len(h) - 1)
    t = (fine - u[k]) / h[k]
    found = (
        y[k] * (1 + 2 * t) * (1 - t) ** 2 + h[k] * slope[k] * t * (1 - t) ** 2
        + y[k + 1] * t**2 * (3 - 2 * t) + h[k] * slope[k + 1] * t**2 * (t - 1)
    )
    return np.exp(fine), found


def moments(axis, curves, parameters):
    which = "the fourth moment of the speed"
    exact = curves[which, "bird"]["points"][0]["exact"]
    rest = parameters["fourth_moment_in_equilibrium"]
    axis.axhspan(exact - 0.004, exact + 0.004, color=mixed(INK, "#ffffff", 0.88), linewidth=0, zorder=1)
    axis.axhline(rest, color=QUIET, linewidth=0.9, linestyle=(0, (3, 2.4)), zorder=1)
    axis.text(0.09, rest + 0.012, "the gas in equilibrium", fontsize=7.0, color=QUIET, va="bottom")
    for name in ("trmc-1", "trmc-2", "trmc-3", "nanbu", "hdsmc-2", "hdsmc-3", "bird"):
        m, points = look(name), curves[which, name]["points"]
        x = np.array([p["x"] for p in points])
        glow(axis, *smooth(x, np.array([p["predicted"] for p in points])), m.colour, width=1.5)
        axis.errorbar(x, [p["measured"]["mean"] for p in points], yerr=[2 * p["measured"]["error"] for p in points], linestyle="none", elinewidth=1.0, zorder=6, **m.points(4.8))
    steps(axis)
    axis.set_ylim(14.50, 15.04)
    axis.set_yticks([14.6, 14.7, 14.8, 14.9, 15.0])
    for name, x, y, side in (("trmc-1", 0.335, 14.792, "left"), ("trmc-2", 0.735, 14.757, "left"), ("trmc-3", 1.18, 14.760, "right"), ("nanbu", 1.16, 14.684, "right")):
        m = look(name)
        badge(axis, x, y, m, name=m.short, side=side, colour=mixed(m.colour, INK, 0.25))
    for i, (name, text) in enumerate((("bird", "Bird"), ("hdsmc-2", "H-DSMC 2"), ("hdsmc-3", "H-DSMC 3: all on the exact line"))):
        badge(axis, (0.105, 0.22, 0.60)[i], 14.518, look(name), name=text, size=6.8, colour=mixed(look(name).colour, INK, 0.25))
    headline(axis, "a", "Long steps of the time relaxed method come out near equilibrium", "Fourth moment of the speed after five mean collision times")


def off(axis, curves):
    which = "the share of the particles that are faster than 3.5 thermal speeds"
    exact = curves[which, "bird"]["points"][0]["exact"]
    scale = 100.0 / exact
    axis.axhline(0, color=INK, linewidth=1.0, zorder=2)
    for name in ("trmc-1", "trmc-2", "trmc-3", "nanbu", "hdsmc-2", "hdsmc-3", "bird"):
        m, points = look(name), curves[which, name]["points"]
        x, y = np.array([p["x"] for p in points]), np.array([scale * p["off"]["mean"] for p in points])
        axis.plot(x, y, color=mixed(m.colour, "#ffffff", 0.45), linewidth=1.2, zorder=3)
        axis.errorbar(x, y, yerr=[2 * scale * p["off"]["error"] for p in points], linestyle="none", elinewidth=1.0, zorder=6, **m.points(4.4))
    steps(axis)
    axis.set_ylim(-2.5, 36)
    axis.set_yticks([0, 10, 20, 30])
    axis.set_yticklabels(["exact", "+10%", "+20%", "+30%"])
    headline(axis, "b", "Fast particles come too soon", "Error in the share beyond 3.5 thermal speeds")


def costs(axis, curves):
    named = [("trmc-3", 0.1), ("trmc-3", 0.5), ("trmc-3", 1.0), ("trmc-3", 2.5), ("trmc-3", 5.0)]
    axis.grid(False)
    rows = [("hdsmc-3", 0.5)] + named
    for row, (name, step) in enumerate(rows):
        pair, replaced = (next(p["measured"]["mean"] for p in curves[q, name]["points"] if p["x"] == step) for q in COST)
        m = look(name)
        axis.barh(-row, pair, height=0.56, color=m.colour, linewidth=0, zorder=3)
        if replaced > 1e-6:
            axis.barh(-row, replaced, left=pair + 0.004, height=0.56, color=mixed(m.colour, "#ffffff", 0.62), linewidth=0, zorder=3)
        axis.annotate("%s" % ("any step" if name == "hdsmc-3" else "step %g" % step), (0, -row), xytext=(-6, 0), textcoords="offset points", ha="right", va="center", fontsize=7.0, color=QUIET)
        badge(axis, 0, -row, m, size=6.6, across=(-45, 0))
    axis.set_yticks([])
    axis.set_ylim(-len(rows) + 0.45, 0.6)
    axis.set_xlim(0, 0.56)
    axis.set_xticks([0, 0.25, 0.5])
    axis.set_xticklabels(["0", "0.25", "0.5"])
    axis.set_xlabel("for each particle in a mean collision time")
    axis.annotate("pairs tested", (0.25, 0.0), ha="center", va="center", fontsize=7.0, fontfamily=MEDIUM, color="white", zorder=7)
    axis.annotate("particles replaced", (0.192, -5.0), xytext=(5, 0), textcoords="offset points", ha="left", va="center", fontsize=7.0, color=QUIET)
    headline(axis, "c", "The work of each", "H-DSMC 3, and time relaxed 3 at five steps", left=-52.0)


def main():
    parameters, curves = read()
    figure = plt.figure(figsize=(TWO, 0.60 * TWO))
    left = figure.add_gridspec(1, 1, left=0.052, right=0.545, top=0.885, bottom=0.115)
    right = figure.add_gridspec(2, 1, left=0.690, right=0.985, top=0.885, bottom=0.115, hspace=0.86, height_ratios=[1.0, 0.95])
    moments(figure.add_subplot(left[0]), curves, parameters)
    off(figure.add_subplot(right[0]), curves)
    costs(figure.add_subplot(right[1]), curves)
    save(figure, "relaxed")


if __name__ == "__main__":
    main()
