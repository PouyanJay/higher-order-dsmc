"""The order of the method: figures-2/order.pdf.

    uv run python second/order.py

The error of what one step leaves, and of what is left at two mean
collision times, against the step: the curves are the theory and the points
the particles (Test 18, results/test-18.json). A point is drawn where the
error that the theory gives is over twice the scatter of the mean of the
runs, whatever was measured there.
"""

import math

import numpy as np

from look import FULL, beside, method, plain, plt, power, save, slope, title

import stored
from figure_order import NAMES, PANELS, off

TITLES = {"a": "error of one step", "b": "error of the stress after two collision times"}


def main():
    figure, axes = plt.subplots(1, 2, figsize=(FULL, 0.46 * FULL))
    figure.subplots_adjust(left=0.062, right=0.928, bottom=0.115, top=0.925, wspace=0.40)
    for axis, (letter, _, _, quantity, rate, time, (low, high)) in zip(axes, PANELS):
        axis.set_xscale("log")
        axis.set_yscale("log")
        axis.set_xlim(0.066, 1.08)
        axis.set_ylim(low, high)
        measured = {c["method"]: c for c in stored.curves("test-18", quantity)}
        for order, name in enumerate(NAMES, 1):
            m = method(name)
            steps = np.geomspace(0.066, 2.0 / (order + 1), 160)
            line = np.array([off(order, rate, time, z) for z in steps])
            axis.plot(steps, line, color=m.colour, zorder=3, linewidth=1.5 if order == 3 else 1.1)
            for p in measured[name]["points"]:
                error = p["measured"]["error"] / p["exact"]
                if abs(p["predicted"] - p["exact"]) / p["exact"] > 2.0 * error and p["x"] < 2.0 / (order + 1) - 1e-9:
                    value = abs(p["measured"]["mean"] - p["exact"]) / p["exact"]
                    axis.errorbar([p["x"]], [value], yerr=[[min(error, 0.9 * value)], [error]], elinewidth=0.8, zorder=5, **m.points(4.0))
            if line[-1] > low:
                beside(axis, m.name, (steps[-1], line[-1]), (4, 0), m.word)
            n = order + (1 if time is None else 0)
            at = {None: 0.098}.get(time, 0.105)
            if order == 2 and time is not None:
                at = 0.20
            x = at * (1.0 if off(order, rate, time, at) > 8 * low else 2.02 if time is None else 2.35)
            y = off(order, rate, time, x)
            if low * 8 < y:
                slope(axis, x, 0.36 * y if time is None else 0.48 * y, n, m.word)
        plain(axis, "x", [0.1, 0.2, 0.5, 1.0], ["0.1", "0.2", "0.5", "1"])
        power(axis, "y", -8 if time is None else -5, 0, 2 if time is None else 1)
        axis.set_xlabel("length of the step, $\\zeta$")
        title(axis, letter, TITLES[letter])
    save(figure, "order")


if __name__ == "__main__":
    main()
