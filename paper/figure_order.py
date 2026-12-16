"""The order of the method: figures/order.pdf.

    uv run python figure_order.py

The error of what one step leaves, and of what is left at two mean
collision times, against the step: the curves are the theory and the points
the particles (Test 18, results/test-18.json). A point is drawn where the
error that the theory gives is over twice the scatter of the mean of the
runs, whatever was measured there, so that no point is chosen for what it
says.
"""

import math

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import stored
import style
from style import INK, TWO, badge, fall, glow, headline, mixed, plt, save

PANELS = (
    ("a", "One step", "The particles that a step leaves uncollided", "what one step leaves of the particles that have not yet collided",
     1.0, None, (1e-9, 4.0)),
    ("b", "The gas after two mean collision times", "What is left of its stress", "what is left at the time of the stress",
     0.5, 2.0, (2e-6, 1.0)),
)
NAMES = ("nanbu", "hdsmc-2", "hdsmc-3", "hdsmc-4", "hdsmc-5")


def left(order, x):
    return sum((-x) ** k / math.factorial(k) for k in range(order + 1))


def off(order, rate, time, z):
    if time is None:
        return abs(left(order, rate * z) / math.exp(-rate * z) - 1.0)
    return abs(left(order, rate * z) ** (time / z) / math.exp(-rate * time) - 1.0)


def main():
    figure, axes = plt.subplots(1, 2, figsize=(TWO, 0.47 * TWO))
    figure.subplots_adjust(left=0.072, right=0.985, bottom=0.125, top=0.845, wspace=0.17)
    for axis, (letter, title, under, quantity, rate, time, (low, high)) in zip(axes, PANELS):
        axis.set_xscale("log")
        axis.set_yscale("log")
        axis.set_xlim(0.066, 1.22)
        axis.set_ylim(low, high)
        measured = {c["method"]: c for c in stored.curves("test-18", quantity)}
        for order, name in enumerate(NAMES, 1):
            m = style.method(name)
            steps = np.geomspace(0.066, 2.0 / (order + 1), 160)
            line = np.array([off(order, rate, time, z) for z in steps])
            fall(axis, steps, line, m.colour, depth=0.20, start=0.34)
            glow(axis, steps, line, m.colour, 1.9 if order == 3 else 1.5, zorder=3)
            for p in measured[name]["points"]:
                error = p["measured"]["error"] / p["exact"]
                if abs(p["predicted"] - p["exact"]) / p["exact"] > 2.0 * error and p["x"] < 2.0 / (order + 1) - 1e-9:
                    value = abs(p["measured"]["mean"] - p["exact"]) / p["exact"]
                    axis.errorbar([p["x"]], [value], yerr=[[min(error, 0.9 * value)], [error]], elinewidth=1.0, capsize=0, linestyle="none", zorder=5, **m.points(4.9))
            if line[-1] > low:
                badge(axis, steps[-1], line[-1], m, name=("Nanbu" if order == 1 else "H-DSMC" if order == 3 else None) if time is None else None)
            slope = order + (1 if time is None else 0)
            at = 0.146 if time is None else 0.070
            if off(order, rate, time, at) > 6.0 * low and off(order, rate, time, at) < high:
                y = off(order, rate, time, at)
                # Turned as the curve is, and clear of it.
                a, b = axis.transData.transform([(at, y), (1.3 * at, off(order, rate, time, 1.3 * at))])
                turn = math.atan2(b[1] - a[1], b[0] - a[0])
                axis.annotate("slope %d" % slope, (at, y), xytext=(-5.5 * math.sin(turn), 5.5 * math.cos(turn)), textcoords="offset points", fontsize=6.6,
                              color=mixed(m.colour, INK, 0.35), ha="left", va="bottom", rotation=math.degrees(turn), rotation_mode="anchor", zorder=8)
        axis.xaxis.set_major_locator(FixedLocator([0.1, 0.2, 0.5, 1.0]))
        axis.xaxis.set_minor_locator(NullLocator())
        axis.yaxis.set_minor_locator(NullLocator())
        axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
        axis.yaxis.set_major_locator(FixedLocator([10.0 ** k for k in range(-9, 1) if low <= 10.0 ** k <= high and (time is not None or k % 2 == 0)]))
        axis.set_xlabel("Collision fraction of a step, $\\zeta$")
        headline(axis, letter, title, under)
    axes[0].set_ylabel("Error")
    save(figure, "order")


if __name__ == "__main__":
    main()
